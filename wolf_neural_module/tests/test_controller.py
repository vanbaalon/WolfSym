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
    out=simplify(expr,strategy='neural',model=M.ControllerPolicy(tmp_path,amortized=False),budget=b,backend='native')
    assert out.check.accepted and replay(out.to_dict())==out.value
    assert out.stats.network_seconds>0 and not out.search_complete
    incompatible=simplify(expr,strategy='neural',model=M.ControllerPolicy(tmp_path),budget=replace(b,catalogue='v1'),backend='native')
    assert incompatible.fallback_reason


@pytest.mark.skipif(not NATIVE,reason='new native controller required')
def test_matched_labels_and_semantic_checks():
    row=next(D.contrast_seeds(1));arrays,metadata,graph=D.matched(row,budget=replace(D.DEFAULT,max_actions=4,max_candidates=1),panel_size=3,maximum=4)
    assert arrays['mask'].sum()>0 and all(e['exact'] for e in graph['edges'])
    assert all(n['check']['points']==8 for n in graph['nodes'])
    assert all(a['continuation_budget']['max_actions']==3 for a in metadata['observations'] if a['status']=='checked')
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


@pytest.mark.skipif(not NATIVE,reason='new native controller required')
def test_recipe_traces_charge_primitives_and_selector_is_train_only(tmp_path):
    from wolfsymb_neural.learning import recipes
    expr=kernel.parse('(x^2-1)/(x-1)');budget=Budget(seconds=2,catalogue='v2',max_depth=1,max_actions=2,max_candidates=1,max_subsets=1)
    result=recipes.search(expr,budget=budget,names=('expand_cancel',))
    assert result.stats.actions_attempted<=2 and len(result.trace)<=1
    assert replay(result.to_dict())==result.value
    with pytest.raises(ValueError,match='train-only'):recipes.fit([{'split':'validation'}])
    selector=recipes.Selector(np.zeros((recipes.DIM,2),np.float32));selector.save(tmp_path,{'split':'train'})
    assert recipes.Selector.load(tmp_path).rank(expr,recipes.NAMES,1)==tuple(sorted(recipes.NAMES))


@pytest.mark.skipif(not NATIVE,reason='new native controller required')
def test_dataset_audit_resume_and_corruption(tmp_path):
    from wolfsymb_neural.garden.store import GardenStore
    from wolfsymb_neural.garden.audit import audit
    from wolfsymb_neural.garden.labels import label_family
    rows=list(D.contrast_seeds(2));budget=replace(D.DEFAULT,max_actions=2,max_candidates=1,max_subsets=1)
    manifest=D.prepare(rows,tmp_path,budget=budget,panel_size=2,maximum=3,workers=1)
    with GardenStore(tmp_path/'garden') as store:
        report=audit(store);assert report['passed'] and report['edges_replayed']>0
        family=store.db.execute('SELECT id FROM families LIMIT 1').fetchone()[0]
        with pytest.raises(ValueError,match='evaluated form'):label_family(store,family,Goal(required_form='common_denominator_factored'))
    again=D.prepare(rows,tmp_path,budget=budget,panel_size=2,maximum=3,workers=1)
    assert manifest['cases']==again['cases']
    D.load(tmp_path)
    tensor=next((tmp_path/'cases').glob('*.safetensors'));raw=bytearray(tensor.read_bytes());raw[-1]^=1;tensor.write_bytes(raw)
    with pytest.raises(ValueError,match='checksum'):D.load(tmp_path)


@pytest.mark.skipif(not NATIVE,reason='new native controller required')
def test_training_resume_matches_uninterrupted(tmp_path):
    from wolfsymb_neural.learning.controller_training import train
    if os.environ.get('MLX_ENABLE_TF32')!='0':pytest.skip('float32 preflight required')
    pytest.importorskip('mlx.core')
    rows=list(D.contrast_seeds(4));held={**rows[-1],'id':'b'*64,'component':'held-control','split':'validation',
                                     'expression_cbor':kernel.encode(kernel.parse('x/(x+1)+3/(x+2)'))}
    dataset=tmp_path/'data';D.prepare([*rows,held],dataset,budget=replace(D.DEFAULT,max_actions=2,max_candidates=1),panel_size=3,maximum=3,workers=1)
    kwargs=dict(epochs=2,batch_size=2,seconds=30)
    train(dataset,tmp_path/'full',**kwargs)
    assert train(dataset,tmp_path/'resume',max_steps=1,**kwargs)['status']=='checkpointed'
    train(dataset,tmp_path/'resume',**kwargs)
    full,_=M.load(tmp_path/'full');resumed,_=M.load(tmp_path/'resume')
    for key in full:np.testing.assert_array_equal(full[key],resumed[key])


@pytest.mark.skipif(not NATIVE or not hasattr(kernel.ws._core.neural.Session,'set_incumbent_callback'),reason='native snapshots required')
def test_isolated_deadline_and_checked_snapshots():
    from wolfsymb_neural.learning.deadline import DeadlineSolver
    with DeadlineSolver() as solver:
        solver.warm()
        out=solver.solve(kernel.parse('(x^2-1)/(x-1)'),budget=Budget(seconds=1,catalogue='v2',max_actions=32,max_candidates=1,max_subsets=1))
        assert out['worker_completed'] and out['snapshots_admitted']>=1
        assert replay(out['result'])==kernel.decode(out['result']['output_cbor'])
        zero=solver.solve(kernel.parse('x+y'),budget=Budget(seconds=0,catalogue='v2'))
        assert zero['result']['trace']==[] and zero['result']['check']['accepted']


def test_resident_requests_rewarm_after_each_retired_worker():
    from wolfsymb_neural.learning.deadline import DeadlineSolver
    events=[]
    class RetiringSolver(DeadlineSolver):
        def warm(self):events.append('warm');self.ready=True
        def solve(self,expr,*,budget=None):
            assert self.ready;events.append('solve');self.ready=False
            return {'worker_completed':False,'resident_worker':True}
    solver=RetiringSolver()
    first=solver.solve_resident(None);second=solver.solve_resident(None)
    assert events==['warm','solve','warm','solve']
    assert first['regime']=='resident-prewarm-each-request/2' and second['resident_prewarm_seconds']>=0


@pytest.mark.skipif(not NATIVE,reason='native resident worker required')
def test_resident_run_restores_real_worker_before_request_clock():
    from wolfsymb_neural.learning.deadline import DeadlineSolver
    with DeadlineSolver() as solver:
        solver.warm();solver._retire()
        result=solver.solve_resident(kernel.parse('x+y'),budget=Budget(seconds=1,catalogue='v3',max_actions=0))
        assert result['resident_worker'] and result['worker_completed']
        assert result['resident_prewarm_seconds']>0
        replay(result['result'])


@pytest.mark.skipif(not NATIVE,reason='native controller required')
def test_cache_eviction_checkpoint_switch_and_overflow_fallback(tmp_path):
    policy=M.initialize();policy['output.b'][0]=1
    module=kernel.ws._core.neural
    session=module.Session(65536);session.install_controller(32,policy['input.w'].ravel().tolist(),policy['input.b'].tolist(),policy['output.w'].ravel().tolist(),policy['output.b'].tolist())
    budget=Budget(seconds=2,catalogue='v2',max_actions=4,max_candidates=1,max_subsets=1)
    session.search(kernel.parse('(x^2-1)/(x-1)'),native_limits(budget),'leaf_count','neural','')
    assert session.cache_info()['controller_feature_entries']<=2
    session.clear();assert session.cache_info()['controller_feature_entries']==0
    policy['input.w'][:]=np.finfo(np.float32).max
    M.save(tmp_path,policy)
    result=simplify(kernel.parse('(x^2-1)/(x-1)'),budget=budget,strategy='neural',model=M.ControllerPolicy(tmp_path,amortized=False),backend='native')
    assert result.fallback_reason and result.check.accepted


def test_generated_contrasts_keep_the_declared_factorization_signal():
    rows=list(D.contrast_seeds(8))
    for i in (0,6):
        first,second=[kernel.decode(r['expression_cbor']) for r in rows[i:i+2]]
        assert kernel.ws.leaf_count(kernel.ws.factor(first))<kernel.ws.leaf_count(first)
        assert kernel.ws.leaf_count(kernel.ws.factor(second))==kernel.ws.leaf_count(second)
        a=A.Encoder().prepare(first).local[first].vector;b=A.Encoder().prepare(second).local[second].vector
        assert not np.array_equal(a,b)


def test_legacy_constructors_still_regenerate_historical_expressions():
    old=next(D._legacy_contrast_seeds(1));new=next(D.contrast_seeds(1))
    assert old['id']!=new['id'] and old['expression_cbor']!=new['expression_cbor']


def test_automatic_backend_uses_python_when_native_is_absent(tmp_path):
    p=M.initialize();M.save(tmp_path,p)
    expr=kernel.parse('(x^2-1)/(x-1)');b=Budget(seconds=2,catalogue='v2',max_actions=8,max_candidates=1,max_subsets=1)
    result=simplify(expr,strategy='neural',model=M.ControllerPolicy(tmp_path),budget=b,backend='auto')
    assert result.check.accepted and replay(result.to_dict())==result.value


def test_recipe_selector_has_expression_recipe_interactions():
    from wolfsymb_neural.learning import recipes
    weights=np.zeros((recipes.DIM,2),np.float32)
    weights[2,0]=2;weights[97+4,0]=2
    selector=recipes.Selector(weights)
    assert selector.rank(kernel.parse('x+y'),('cancel','factor'),1)[0]=='cancel'
    assert selector.rank(kernel.parse('(x+y)^2'),('cancel','factor'),1)[0]=='factor'


def test_auxiliary_loss_reaches_shared_policy_parameters():
    mx=pytest.importorskip('mlx.core')
    p={k:mx.array(v) for k,v in M.initialize().items()};left=np.zeros((1,96),np.float32);right=left.copy();right[0,6]=3
    b={'x':mx.zeros((1,2,A.DIM)),'mask':mx.zeros((1,2)),'benefit':mx.zeros((1,2)),'ns2_benefit':mx.zeros((1,2)),
       'steps':mx.zeros((1,2)),'log_seconds':mx.zeros((1,2)),'cost_mask':mx.zeros((1,2)),'censored':mx.zeros((1,2)),
       'semantic_left':mx.array(left),'semantic_right':mx.array(right),'semantic_equal':mx.ones((1,)),'semantic_mask':mx.ones((1,))}
    _,grads=mx.value_and_grad(lambda q:M.loss(q,b,xp=mx,semantic_weight=1))(p)
    assert all(np.isfinite(np.asarray(g)).all() for g in grads.values())
    assert np.any(np.asarray(grads['input.w'])[:96]!=0)
    assert np.all(np.asarray(grads['input.w'])[96:]==0)


@pytest.mark.skipif(not NATIVE,reason='new native runtime required')
def test_teacher_resource_bounds_include_selected_action():
    row=next(D.contrast_seeds(1));arrays,meta,record=D.matched(row,budget=replace(D.DEFAULT,max_actions=4,max_depth=2,max_candidates=1),panel_size=3,maximum=4)
    assert len(record['nodes'])<=4
    for observation in meta['observations']:
        if observation['status']=='checked':
            assert observation['steps']<=2
            assert observation['continuation_budget']['max_actions']==3
            assert observation['continuation_budget']['max_depth']==1


@pytest.mark.skipif(not NATIVE,reason='new native runtime required')
def test_declared_construction_guards_enter_state_identity():
    expr=kernel.parse('x^2+2*x+1');guard=kernel.parse('y')
    condition={'kind':'nonzero','digest':kernel.digest(guard),'expression':kernel.text(guard),'expression_cbor':kernel.encode(guard)}
    row={'id':'f'*64,'expression_cbor':kernel.encode(expr),'component':'test','split':'train','conditions':(condition,),
         'provenance':{'source':'fixture'}}
    _,_,record=D.matched(row,budget=replace(D.DEFAULT,max_actions=2,max_candidates=1),panel_size=2,maximum=3)
    assert all(condition in n['conditions'] for n in record['nodes'])
    assert all(n['check']['guards']==1 for n in record['nodes'])


def test_variable_argument_sees_degree_inside_a_shared_outer_factor():
    from wolfsymb_neural.actions import domain_digest
    expr=kernel.parse('(x^2+y)*z');domain=domain_digest(expr)
    actions=[Action(kernel.digest(expr),kernel.digest(expr),'collect',ACTION_V2,ActionArguments(variable=kernel.digest(kernel.parse(v))),domain) for v in ('x','y')]
    x=A.Encoder().prepare(expr).actions(actions)
    assert x[0,405]>x[1,405]>0


def test_modular_inconclusive_is_unadmitted_not_a_disagreement():
    from wolfsymb_neural.errors import VerificationError
    expr=kernel.parse('x/2147483647')
    with pytest.raises(D.InconclusiveCheck):D._modular(expr,expr,'0'*64,D.DEFAULT)


def test_unknown_reference_does_not_supervise_an_advantage_offset():
    p=M.initialize();x=np.zeros((1,2,A.DIM),np.float32)
    b={'x':x,'mask':np.ones((1,2),np.float32),'benefit':np.array([[.5,0]],np.float32),'ns2_benefit':np.array([[.49,-.01]],np.float32),
       'steps':np.ones((1,2),np.float32),'log_seconds':np.zeros((1,2),np.float32),'cost_mask':np.zeros((1,2),np.float32),
       'censored':np.zeros((1,2),np.float32),'semantic_left':np.zeros((1,96),np.float32),'semantic_right':np.zeros((1,96),np.float32),
       'semantic_equal':np.ones(1,np.float32),'semantic_mask':np.zeros(1,np.float32),'reference_gain':np.zeros(1,np.float32),'reference_known':np.zeros(1,np.float32)}
    a=np.zeros((1,2,3),np.float32);c=a.copy();c[:,:,0]=10
    np.testing.assert_allclose(M.loss(p,b,objective='b2_advantage',predictions=a),M.loss(p,b,objective='b2_advantage',predictions=c))


@pytest.mark.skipif(not NATIVE,reason='native data builder required')
def test_frozen_derived_view_cannot_be_overwritten_by_prepare(tmp_path):
    path=tmp_path/'dataset.json';path.write_text('{"frozen":true}')
    with pytest.raises(FileExistsError,match='frozen derived view'):D.prepare(list(D.contrast_seeds(1)),tmp_path,workers=1)
    assert path.read_text()=='{"frozen":true}'
