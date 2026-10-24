"""Information preservation, fair teachers, native parity and bounded training."""
from dataclasses import replace
import json
import os
import numpy as np
import pytest
from wolfsymb_neural import kernel,Budget,Goal,simplify
from wolfsymb_neural.actions import enumerate_actions
from wolfsymb_neural.check import replay
from wolfsymb_neural.contracts import Action,ActionArguments,ACTION_V2
from wolfsymb_neural.errors import ResourceLimit
from wolfsymb_neural.learning import arithmetic as A,controller as M,relational as R,controller_data as D
from wolfsymb_neural.search.native import available,native_limits,from_raw_action

NATIVE=available() and hasattr(kernel.ws._core.neural.Session,'controller_panel')


def root(text,op='factor'):
    e=kernel.parse(text);a=Action(kernel.digest(e),kernel.digest(e),op)
    return e,a,A.Encoder().prepare(e).actions([a])


def test_coefficients_and_variable_incidence_are_distinguished():
    _,_,a=root('4*x^2+12*x*y+9*y^2');_,_,b=root('5*x^2+12*x*y+9*y^2')
    assert not np.array_equal(a,b)
    _,_,a=root('a*d+a*e+a*f+b*d+b*e+b*f+c*d+c*e+c*f')
    _,_,b=root('a*b+b*c+c*a+d*e+e*f+f*d+a*d+b*e+c*f')
    assert a[0,90]==0 and b[0,90]>0


def test_name_free_features_and_sparse_context():
    a,_,f=root('(x+y)^2/(x-y)');b,_,g=root('(v+u)^2/(v-u)')
    np.testing.assert_allclose(f,g,atol=1e-7)
    p=R.initialize();ea=A.Encoder().prepare(a);eb=A.Encoder().prepare(b)
    np.testing.assert_allclose(R.context(p,ea.sparse())[ea.sparse()['root']],R.context(p,eb.sparse())[eb.sparse()['root']],atol=1e-6)
    assert sum(v.size for v in p.values())<50000


def test_bounded_exact_digits_and_owning_cache():
    encoder=A.Encoder(entries=2)
    e=kernel.parse(str(2**127+123)+'*x+1');f=encoder.prepare(e)
    assert len(encoder.cache)<=2
    assert f.expr==e
    with pytest.raises(ResourceLimit):encoder.prepare(kernel.parse(str(2**128)+'*x+1'))
    encoder.clear();assert not encoder.cache


@pytest.mark.skipif(not NATIVE,reason='new native controller required')
@pytest.mark.parametrize('text',['4*x^2+12*x*y+9*y^2','-3/7*x^2+17/11*x+2','1/(x+1)+1/(x+2)','a*b+b*c+c*a+d*e+e*f+f*d+a*d+b*e+c*f'])
def test_native_feature_and_action_id_parity(text):
    budget=Budget(catalogue='v2',max_candidates=4,max_subsets=4);expr=kernel.parse(text)
    rows,_=kernel.ws._core.neural.Session().controller_panel(expr,native_limits(budget))
    actions=[from_raw_action(r,budget) for r in rows];f=A.Encoder().prepare(expr,budget=budget).actions(actions,budget=budget)
    np.testing.assert_allclose(f,np.asarray([r['features'] for r in rows]),atol=1e-6,rtol=1e-6)
    assert [r['action_id'] for r in rows]==[a.id for a in actions]


@pytest.mark.skipif(not NATIVE,reason='new native controller required')
@pytest.mark.parametrize('width',[0,32,64])
def test_numpy_native_all_heads_and_safe_checkpoint(tmp_path,width):
    p=M.initialize(0,width);M.save(tmp_path,p,width=width);weights,m=M.load(tmp_path)
    x=np.random.default_rng(1).normal(size=(16,A.DIM)).astype(np.float32)
    native=kernel.ws._core.neural.controller_predict(width,p['input.w'].ravel().tolist(),p['input.b'].tolist(),
        p.get('output.w',np.array([])).ravel().tolist(),p.get('output.b',np.array([])).tolist(),x.tolist())
    np.testing.assert_allclose(M.forward(p,x),native,atol=1e-5,rtol=1e-4)
    assert sum(v.size for v in p.values())<50000
    path=tmp_path/m['weights']['file'];path.write_bytes(path.read_bytes()[:-4])
    with pytest.raises(ValueError,match='checksum'):M.load(tmp_path)


@pytest.mark.skipif(not NATIVE,reason='new native controller required')
def test_native_explicit_search_replays_and_fallback(tmp_path):
    p=M.initialize();p['output.b'][0]=1;M.save(tmp_path,p)
    expr=kernel.parse('(x^2-1)/(x-1)');b=Budget(seconds=10,catalogue='v2',max_actions=24,max_candidates=2,max_subsets=2)
    out=simplify(expr,strategy='neural',model=M.ControllerPolicy(tmp_path),budget=b,backend='native')
    assert out.check.accepted and replay(out.to_dict())==out.value
    assert out.stats.network_seconds>0 and not out.search_complete
    incompatible=simplify(expr,strategy='neural',model=M.ControllerPolicy(tmp_path),budget=replace(b,catalogue='v1'),backend='native')
    assert incompatible.fallback_reason


@pytest.mark.skipif(not NATIVE,reason='new native controller required')
def test_matched_labels_and_semantic_checks():
    row=next(D.contrast_seeds(1));arrays,metadata,graph=D.matched(row,budget=replace(D.DEFAULT,max_actions=4,max_candidates=1),panel_size=3,maximum=4)
    assert arrays['mask'].sum()>0 and all(e['exact'] for e in graph['edges'])
    assert all(n['check']['points']==8 for n in graph['nodes'])
    assert all(a['continuation_budget']['max_actions']==4 for a in metadata['observations'] if a['status']=='checked')
    assert arrays['semantic_equal'] in (0,1)


def test_mlx_loss_and_sparse_gradients():
    mx=pytest.importorskip('mlx.core')
    if os.environ.get('MLX_ENABLE_TF32')!='0':pytest.skip('float32 preflight required')
    _,_,x=root('4*x^2+12*x*y+9*y^2');x=np.repeat(x[None,:],3,axis=1)
    b={'x':x,'mask':np.ones((1,3),np.float32),'benefit':np.array([[.5,0,.2]],np.float32),'ns2_benefit':np.array([[.48,-.01,.15]],np.float32),
       'steps':np.ones((1,3),np.float32),'log_seconds':np.full((1,3),-10,np.float32),'cost_mask':np.ones((1,3),np.float32),
       'censored':np.zeros((1,3),np.float32),'semantic_left':x[:,0,:96],'semantic_right':x[:,0,96:192],
       'semantic_equal':np.ones(1,np.float32),'semantic_mask':np.ones(1,np.float32)}
    p=M.initialize();w={k:mx.array(v) for k,v in p.items()};mb={k:mx.array(v) for k,v in b.items()}
    for mode in ('pairwise','soft_ce'):
        for objective in ('terminal','ns2'):
            value,grads=mx.value_and_grad(lambda q:M.loss(q,mb,xp=mx,mode=mode,objective=objective))(w)
            assert np.isfinite(float(value)) and all(np.isfinite(np.asarray(v)).all() for v in grads.values())
            np.testing.assert_allclose(float(value),M.loss(p,b,mode=mode,objective=objective),atol=1e-5,rtol=1e-4)
    expr=kernel.parse('(x+y)^2/(x-y)');prepared=A.Encoder().prepare(expr)
    graph=prepared.sparse();r=R.initialize();mr={k:mx.array(v) for k,v in r.items()}
    np.testing.assert_allclose(R.context(r,graph),np.asarray(R.context(mr,graph,xp=mx)),atol=1e-5,rtol=1e-4)
    _,grads=mx.value_and_grad(lambda p:mx.sum(R.context(p,graph,xp=mx)**2))(mr)
    assert all(np.isfinite(np.asarray(v)).all() for v in grads.values())
