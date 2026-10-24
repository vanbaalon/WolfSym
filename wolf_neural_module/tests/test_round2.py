"""Informative-only fitting cannot select on held data or become a solver."""
from dataclasses import replace
import os
import numpy as np
import pytest
from wolfsymb_neural import kernel
from wolfsymb_neural.learning import controller as M, controller_data as D
from wolfsymb_neural.learning.controller_training import ranking_metrics,train
from wolfsymb_neural.learning.round2 import informative,select_cases,pin
from wolfsymb_neural.search.native import available


def test_informative_selection_preserves_masks_ancestry_and_train_boundary(tmp_path):
    b={'benefit':np.array([[0.,1.,2.],[.1,.1,1.],[1.,0.,0.]],np.float32),
       'mask':np.array([[1.,1.,0.],[1.,1.,0.],[1.,0.,0.]],np.float32)}
    assert informative(b).tolist()==[True,False,False]
    rows=[{'id':str(i),'component':g,'split':'train'} for i,g in enumerate(('a','a','b'))]
    result=select_cases(rows,[True,True,True],3)
    assert len(result)==3 and {next(r['component'] for r in rows if r['id']==k) for k in result[:2]}=={'a','b'}
    with pytest.raises(ValueError,match='TRAIN'):select_cases([{**rows[0],'split':'validation'}],[True])
    pin(tmp_path/'config.json',{'a':1})
    with pytest.raises(ValueError,match='configuration changed'):pin(tmp_path/'config.json',{'a':2})


def test_policy_only_masks_unknown_and_shares_credit_for_near_best():
    p=M.initialize(0,0);x=np.zeros((1,3,412),np.float32)
    b={'x':x,'mask':np.array([[1,1,0]],np.float32),'benefit':np.array([[1,.9995,100]],np.float32)}
    value=M.loss(p,b,mode='near_best',components='policy_only')
    assert value==pytest.approx(np.log(2),abs=1e-6)
    b['benefit'][0,2]=-999
    assert M.loss(p,b,mode='near_best',components='policy_only')==value
    assert np.isfinite(M.loss(p,{**b,'mask':np.zeros((1,3),np.float32)},mode='near_best',components='policy_only'))
    # The cost/stop/semantic tensors are deliberately absent: no auxiliary loss.
    with pytest.raises(ValueError):M.loss(p,b,components='unknown')


def test_quantized_metrics_use_action_ids_and_exclude_unresolved():
    p=M.initialize(0,0);p['input.w'][:]=0
    b={'x':np.zeros((1,3,412),np.float32),'mask':np.array([[1,1,0]],np.float32),
       'benefit':np.array([[0,1,9]],np.float32)}
    assert ranking_metrics(p,b,[['z','a','0']])['mean_best_known_regret']==0
    assert ranking_metrics(p,b,[['a','z','0']])['mean_best_known_regret']==1
    with pytest.raises(ValueError,match='candidate'):ranking_metrics(p,b,[['only-one']])


def test_conditional_head_changes_operation_order_by_expression_and_roundtrips(tmp_path):
    p=M.initialize(0,0,conditional=True);p['input.w'][:]=0;p['input.b'][:]=0
    # Two candidates share context, but use different operation identities.
    x=np.zeros((2,2,412),np.float32);x[:,:,411]=1
    x[0,:,0]=0;x[1,:,0]=1;x[:,0,384]=1;x[:,1,385]=1
    p['policy.op'][0,0]=1;p['policy.op'][0,1]=-1
    p['policy.op'][-1,0]=-.5;p['policy.op'][-1,1]=.5
    out=M.forward(p,x)[:,:,0]
    assert out[0].argmax()==1 and out[1].argmax()==0
    manifest=M.save(tmp_path,p,width=0)
    assert manifest['schema']=='arithmetic-controller/3'
    loaded,_=M.load(tmp_path)
    np.testing.assert_array_equal(M.forward(loaded,x),M.forward(p,x))
    assert sum(v.size for v in p.values())<50000
    with pytest.raises(ValueError,match='compatible inference'):M.ControllerPolicy(tmp_path)
    mx=pytest.importorskip('mlx.core')
    if os.environ.get('MLX_ENABLE_TF32')=='0':
        np.testing.assert_allclose(M.forward({k:mx.array(v) for k,v in p.items()},mx.array(x),xp=mx),M.forward(p,x),atol=1e-5,rtol=1e-4)


@pytest.mark.skipif(not available(),reason='optional native runtime')
def test_diagnostic_fit_resume_is_exact_and_held_ids_are_rejected(tmp_path):
    if os.environ.get('MLX_ENABLE_TF32')!='0':pytest.skip('float32 preflight required')
    pytest.importorskip('mlx.core')
    rows=list(D.contrast_seeds(4));held={**rows[-1],'id':'b'*64,'component':'held-control','split':'validation',
        'expression_cbor':kernel.encode(kernel.parse('x/(x+1)+3/(x+2)'))}
    dataset=tmp_path/'data'
    manifest=D.prepare([*rows,held],dataset,budget=replace(D.DEFAULT,max_actions=2,max_candidates=1),panel_size=3,maximum=3,workers=1)
    ids=[r['id'] for r in manifest['cases'] if r['split']=='train' and 'tensors' in r]
    kwargs=dict(epochs=4,batch_size=1,seconds=30,components='policy_only',mode='near_best',semantic_weight=0,
        fit_case_ids=ids,diagnostic=True,sampler='uniform',selection_metric='mean_best_known_regret')
    report=train(dataset,tmp_path/'full',**kwargs)
    assert report['executed_steps']==4*len(ids) and report['selected_on']=='train'
    assert report['initial_validation'] is None and report['parameter_delta_l2']>0
    assert all(np.isfinite(u['gradient_norm']) for u in report['updates'])
    assert train(dataset,tmp_path/'resume',max_steps=1,**kwargs)['status']=='checkpointed'
    train(dataset,tmp_path/'resume',**kwargs)
    a,_=M.load(tmp_path/'full');b,_=M.load(tmp_path/'resume')
    for k in a:np.testing.assert_array_equal(a[k],b[k])
    with pytest.raises(ValueError,match='diagnostic fitting'):M.ControllerPolicy(tmp_path/'full'/'best')
    with pytest.raises(ValueError,match='TRAIN'):train(dataset,tmp_path/'bad',**{**kwargs,'fit_case_ids':[held['id']]})
    with pytest.raises(ValueError,match='configuration differs'):train(dataset,tmp_path/'resume',**{**kwargs,'selection_metric':'policy_ce'})
