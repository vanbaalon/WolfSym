from copy import deepcopy
import numpy as np
import pytest
from wolfsymb_neural.learning import mechanism_admission as A,inner_partition as P,controller as M,controller_data as D,teacher_lineage as L
from wolfsymb_neural.serialization import digest_json
from wolfsymb_neural.learning.performance import save
from wolfsymb_neural.learning.checkpoint import sha
from test_typed_coverage import store


def inputs():
    roots=[{'id':digest_json(['old',i]),'component':f'g-{i}','split':'train','provenance':{'external_expression_used':False}} for i in range(16)]
    partition=P.freeze(roots,{},identity={});group=next(g for g in partition['groups'] if g['inner_split']=='fit');anchor=group['record_ids'][0]
    d={'schema':'owned/1','kind':'legacy','family':'linear_elimination','component':group['canonical_component'],
        'split':'train','key':'elim:deg=7,nested=True','index':1}
    c={'id':digest_json(['new',1]),'descriptor':d,'canonical':'c','renaming':'r','digest':'d','leaves':123,'stratum':'100_299',
        'mechanism_class':'nested_elimination','training_admitted':False}
    old={**c,'id':anchor,'descriptor':{**d,'key':'elim:deg=5,nested=False','index':0},'canonical':'old-c','renaming':'old-r','digest':'old-d'}
    index={digest_json(r['descriptor']):{**r,'status':'screened'} for r in (old,c)}
    selected=A.check_candidates([c],index,partition,{k:set() for k in A.ISOLATION},set())
    receipt={'schema':A.VERSION+'/receipt','inner_partition':partition['id'],'cases':[{**selected[0],'status':'admitted','training_admitted':True}]}
    receipt['id']=digest_json(receipt)
    lineage=L.make(partition['id'],[{'kind':'deterministic_b2','checkpoint':None,'path':'fixture','sha256':'a'*64}])
    p={'source_root_id':c['id'],'candidate_context_parent':anchor,'descriptor':d,'external_expression_used':False,
        'ancestry_admission':receipt['id'],'teacher_lineage':lineage,'training_admitted':True,
        'ancestry_anchor_relation':selected[0]['ancestry_relation']}
    row={'id':c['id'],'component':d['component'],'split':'train','provenance':p}
    return c,old,index,partition,selected,receipt,row


def test_admission_preserves_new_mathematical_identity_and_old_partition():
    c,old,index,partition,selected,receipt,row=inputs();before=deepcopy(partition)
    assert selected[0]['registered_anchor']==old['id'] and row['provenance']['source_root_id']!=old['id']
    A.verify_admission(row,receipt,partition)
    assert P.role(row,partition)=='fit' and partition==before
    bad=deepcopy(row);bad['provenance']['source_root_id']=old['id']
    with pytest.raises(ValueError,match='admission'):A.verify_admission(bad,receipt,partition)
    bad=deepcopy(row);bad['provenance']['evaluation_only']=True
    with pytest.raises(ValueError,match='admission'):A.verify_admission(bad,receipt,partition)


def test_protected_keys_reused_roots_and_unregistered_recipes_are_rejected():
    c,old,index,partition,*_=inputs();empty={k:set() for k in A.ISOLATION}
    with pytest.raises(ValueError,match='overlaps'):A.check_candidates([c],index,partition,{**empty,'renaming':{'r'}},set())
    with pytest.raises(ValueError,match='unused'):A.check_candidates([c],index,partition,empty,{c['id']})
    with pytest.raises(ValueError,match='duplicate'):A.check_candidates([c,c],index,partition,empty,set())
    with pytest.raises(ValueError,match='anchor'):A.check_candidates([c],{digest_json(c['descriptor']):index[digest_json(c['descriptor'])]},partition,empty,set())


def test_fitting_extension_masks_only_new_returns_and_never_repartitions(tmp_path):
    c,old,index,partition,selected,receipt,row=inputs();base=tmp_path/'base';new=tmp_path/'new'
    b,_=store(base,old['id']);b.update(component=row['component'],provenance={**row['provenance'],'source_root_id':old['id']})
    n,_=store(new,c['id']);n.update(component=row['component'],provenance=row['provenance'])
    for path,case in ((base,b),(new,n)):
        m={'schema':D.VERSION,'identity':{'features':'arithmetic-relations/5'},'cases':[case]}
        if path==base:m['root_holdout']={'id':'unchanged-original-fold','case_roles':{case['id']:'train'}}
        m['id']=digest_json(m);save(path/'dataset.json',m)
    original=sha(new/'cases'/(c['id']+'.safetensors'));arrays={}
    for arm,hidden in (('control',True),('labels',False)):
        m=A.fitting_extension(base,new,tmp_path/arm,partition,receipt,hidden)
        arrays[arm],_=D.load(tmp_path/arm,require_clean_teacher=True)
        assert 'root_holdout' not in m and m['original_root_fold_unchanged']=='unchanged-original-fold'
    np.testing.assert_array_equal(arrays['control']['train']['x'],arrays['labels']['train']['x'])
    assert arrays['control']['train']['mask'][0].sum()==3 and arrays['control']['train']['mask'][1].sum()==0
    assert arrays['labels']['train']['mask'][1].sum()==3 and not arrays['control']['train']['witness_floor_mask'][1].any()
    assert sha(new/'cases'/(c['id']+'.safetensors'))==original


def test_capacity_features_exactly_reproduce_conditional_benefit_head():
    x=np.random.default_rng(4).normal(size=(5,2,413)).astype(np.float32);p=M.initialize(3,0,conditional=True,catalogue='v3')
    for key in ('policy.op','policy.inner','policy.coeff'):p[key][:]=np.random.default_rng(5).normal(0,.01,p[key].shape)
    weights=np.concatenate((p['input.w'][:,0],p['input.b'][:1],*(p[key].ravel() for key in ('policy.op','policy.inner','policy.coeff'))))
    np.testing.assert_allclose(A.benefit_design(x)@weights,M.forward(p,x)[:,:,0],atol=1e-5,rtol=1e-4)


def test_capacity_diagnostic_detects_opposite_labels_on_aliased_features():
    x=np.random.default_rng(0).normal(size=(1,2,413)).astype(np.float32);x=np.repeat(x,2,axis=0)
    b={'x':x,'mask':np.ones((2,2),np.float32),'ns2_benefit':np.array([[.5,.1],[.1,.5]],np.float32)}
    r=A.capacity_probe(b)
    assert r['rank']==1 and r['max_pair_return_residual']>.39 and r['not_for_search']
    b['ns2_benefit'][1]=b['ns2_benefit'][0]
    assert A.capacity_probe(b)['max_pair_return_residual']<1e-8


def test_mechanism_sampler_balances_recipes_inside_the_same_ancestry():
    from wolfsymb_neural.learning.controller_training import sampling_probabilities
    rows=[{'component':'group','provenance':{'descriptor':{'schema':'owned/1','component':'group','kind':'legacy',
        'family':'linear_elimination','key':'nested='+str(flag)}}} for flag in (False,False,True)]
    _,old=sampling_probabilities(rows,'ancestry_uniform');owners,new=sampling_probabilities(rows,'mechanism_uniform')
    np.testing.assert_allclose(old,[1/3]*3);np.testing.assert_allclose(new,[.25,.25,.5])
    assert owners[0]==owners[1] and owners[0]!=owners[2]
    rows[2]['provenance']['descriptor']['component']='different'
    with pytest.raises(ValueError,match='component'):sampling_probabilities(rows,'mechanism_uniform')


def test_target_comparisons_include_proper_operand_and_locality_controls():
    from wolfsymb_neural import kernel,Budget
    from wolfsymb_neural.learning import path_context as X
    from wolfsymb_neural.search.native import available
    if not available('v3'):pytest.skip('native catalogue optional')
    b=Budget(catalogue='v3',max_candidates=8,max_subsets=8,max_terms=20000)
    expr=kernel.parse('(x^3+2*x^2+3*x+4)/(x+1)+(y^3+3*y^2+5*y+1)/(y+2)');guards=kernel.conditions(expr,b)
    row={'id':'a'*64,'expression_cbor':kernel.encode(expr),'conditions':guards,'provenance':{},
        'path_context':X.capture(expr,None,guards,b,{})}
    rows=A.target_panels(row,b,['proper_rational','proper_polynomial'])
    assert rows and {r['provenance']['probe_target_role'] for r in rows}=={'proper_rational','proper_polynomial'}
    for r in rows:
        root,num,local,den=r['required_panel_actions']
        assert root['target']==root['source'] and num['target']!=num['source']
        assert num['target']==local['target']==den['target'] and r['panel_action_limit']==4
        assert (num['operation'],local['operation'],den['operation'])==('num','factor','den')
