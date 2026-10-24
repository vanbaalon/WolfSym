"""Trajectory admission, checked supervision and reusable inference contexts."""
import copy
import json
import os
import pytest
np=pytest.importorskip('numpy')
from wolfsymb_neural import kernel, Budget, Goal
from wolfsymb_neural.actions import enumerate_actions
from wolfsymb_neural.errors import VerificationError
from wolfsymb_neural.learning import multistep as T, features as F, model as M


def row():
    from wolfsymb_neural.data.multistep_strategy import Strategy
    expr=kernel.parse('3/(s+1)+2/(t+1)+(s-1)/((s+1)*(t+1))+5/(s+t)')
    s,t=kernel.ws.symbols('s t');strategy=Strategy(expr,kernel.conditions(expr,Budget()))
    from wolfsymb_neural.data.multistep_strategy import den_factors
    strategy.merge(strategy.root,lambda a:(t+1) in den_factors(a))
    strategy.den(strategy.term(lambda a:any(f.kind=='add' and len(f.args)==4 for f in den_factors(a))),'factor')
    strategy.merge(strategy.root,lambda a:(s+1) in den_factors(a))
    return {'id':'a'*64,'slot':'fixture','family':'fixture','expression_cbor':kernel.encode(expr),
            'reference_cbor':kernel.encode(strategy.state),'reference_digest':kernel.digest(strategy.state),
            'conditions':{'construction':[],'action_conditions':strategy.conditions},'trace':strategy.steps}


def test_related_families_and_motifs_never_cross_splits():
    def item(f,g,m):return dict(id=f,slot=f,family=f,group=g,inspiration={'motifs':[{'motif_index':m}]},keys={})
    records=[item('a','same',0),item('b','same',1),item('c','other',1),item('d','holdout',2)]
    split=T.partition(records);roles={r['family']:r['split'] for r in split['records']}
    assert roles=={'a':'train','b':'train','c':'train','d':'validation'}
    other={r['family']:r['split'] for r in T.partition(list(reversed(records)))['records']}
    assert other==roles


def test_cycle_erasure_preserves_last_exit_and_not_uphill_moves():
    a,b,c,d=[kernel.parse(s) for s in ('x','x+y','x+y+z','y')]
    states,moves,removed=T.erase_cycles([a,b,c,b,d],list('ABCD'))
    assert states==[a,b,d] and moves==['A','D'] and removed==2


def test_replayed_trajectory_masks_unknowns_and_has_terminal_value():
    arrays,receipt=T.supervise(row(),negatives=1)
    assert receipt['original_steps']==3 and receipt['trace_check'].startswith('exact')
    assert len(arrays['root'])==4 and receipt['counterfactuals_checked']>0
    assert not arrays['policy_mask'][-1].any() and arrays['stop_target'][-1]==1
    assert not arrays['policy_target'][arrays['policy_mask']==0].any()
    assert np.all(arrays['policy_mask'].sum(axis=1)<=2)
    assert np.isfinite(arrays['cost_target']).all()
    bad=row();bad['trace'][0]['after']='0'*64
    with pytest.raises(VerificationError,match='endpoint'):T.supervise(bad)


def test_terminal_sample_has_finite_loss_and_gradient():
    mx=pytest.importorskip('mlx.core')
    if os.environ.get('MLX_ENABLE_TF32')!='0':pytest.skip('requires full float32')
    from wolfsymb_neural.learning.training import losses
    arrays,_=T.supervise(row(),negatives=1)
    b={k:mx.array(v[-1:]) for k,v in arrays.items()};p={k:mx.array(v) for k,v in M.initialize().items()}
    value,grads=mx.value_and_grad(lambda w:losses(w,b,xp=mx,max_depth=int(arrays['level'].max())))(p)
    assert np.isfinite(float(value)) and all(np.isfinite(np.asarray(g)).all() for g in grads.values())


def test_ragged_batch_preserves_outputs():
    a=F.encode(kernel.parse('x'),[]);b=F.encode(kernel.parse('(x+y)^3'),[])
    n=F.trim_batch(F.batch([a]))['node'].shape[1]
    tiny={k:v[0] for k,v in F.trim_batch(F.batch([a])).items()}
    full={k:v[0] for k,v in F.trim_batch(F.batch([b])).items()}
    ragged={k:T.Ragged([tiny[k],full[k]],k) if k in {'node','node_mask','level','adj','subset'}
            else np.stack([tiny[k],full[k]]) for k in a}
    assert ragged['adj'][[0,1]].shape[1]>n
    outputs=M.forward(M.initialize(),{k:v[[0,1]] for k,v in ragged.items()})
    expected=M.forward(M.initialize(),F.batch([a,b]))
    for key in outputs:np.testing.assert_allclose(outputs[key],expected[key],atol=1e-5,rtol=1e-4)


def test_multi_panel_ranking_reuses_state_and_preserves_scores(tmp_path,monkeypatch):
    from wolfsymb_neural.learning import checkpoint as C,inference as I
    expr=kernel.parse('(x+y)^3/(x-y)');budget=Budget(catalogue='v2',max_candidates=32)
    actions,_=enumerate_actions(expr,budget=budget)
    assert len(actions)>4
    params=M.initialize();C.save(tmp_path,params,shape=F.Shape(actions=4))
    policy=I.NeuralPolicy(tmp_path);calls=[];context=I.context
    def counted(*a,**k):calls.append(1);return context(*a,**k)
    monkeypatch.setattr(I,'context',counted)
    ranked=policy.rank(expr,actions,goal=Goal(),budget=budget,conditions=())
    scores=[]
    for start in range(0,len(actions),4):
        panel=actions[start:start+4]
        features=F.trim_batch(F.batch([F.encode(expr,panel,shape=F.Shape(actions=4),budget=budget)]))
        scores.extend(M.forward(params,features)['policy'][0,:len(panel)])
    assert ranked==tuple(actions[i] for i in M.ranking(np.array(scores),actions))
    assert 0<=policy.estimate(expr,100,goal=Goal(),budget=budget,conditions=())<=100
    assert len(calls)==1
    policy.clear();assert not policy._contexts


def test_multistep_loader_rejects_corruption_and_path_escape(tmp_path):
    from wolfsymb_neural.learning.checkpoint import write_tensors,sha
    arrays,_=T.supervise(row(),negatives=1);path=tmp_path/'cases'/('a'*64+'.safetensors')
    write_tensors(path,arrays)
    case={'id':'a'*64,'split':'train','shapes':{k:list(v.shape) for k,v in arrays.items()},'tensor_sha256':sha(path)}
    with pytest.raises(ValueError,match='identity'):
        T.load_dataset(tmp_path,{'cases':[dict(case,id='../escape')]})
    path.write_bytes(path.read_bytes()[:-1])
    with pytest.raises(ValueError,match='checksum'):T.load_dataset(tmp_path,{'cases':[case]})


@pytest.mark.parametrize('fail',[False,True])
def test_value_frontier_and_in_run_fallback(monkeypatch,fail):
    from wolfsymb_neural.search import baselines
    from wolfsymb_neural.contracts import Action
    values=[kernel.parse(f'(x+y)^{i}-({kernel.text(kernel.ws.expand(kernel.parse(f"(x+y)^{i}")))})')
            for i in range(2,7)]
    s,a,b,c,d=values;graph={s:(a,b),a:(c,),b:(d,),c:(),d:()}
    costs=dict(zip(values,(100,10,20,5,7)));expanded=[];enabled=[True]
    def catalogue(expr,**kwargs):
        expanded.append(expr)
        return tuple(Action(kernel.digest(expr),kernel.digest(child),'factor') for child in graph[expr]),True
    def apply(expr,action,**kwargs):return next(e for e in graph[expr] if kernel.digest(e)==action.target)
    def priority(expr,cost,*args):
        if fail and expr==b:enabled[0]=False
        return 1000 if expr==a else 0
    monkeypatch.setattr(baselines,'enumerate_actions',catalogue)
    monkeypatch.setattr(baselines,'execute',apply)
    monkeypatch.setattr(baselines,'measure',lambda expr,*a,**k:costs[expr])
    result=baselines.search(s,budget=Budget(seconds=30,max_states=5,max_actions=4),
                            _frontier_priority=priority,_priority_active=lambda:enabled[0])
    assert expanded==([s,a,c,b,d] if fail else [s,b,d,a,c])
    assert result.complexity_after==5 and result.stats.actions_attempted==4


def test_finetune_starts_from_pinned_weights_and_rejects_changed_parent(tmp_path,monkeypatch):
    pytest.importorskip('mlx.core')
    if os.environ.get('MLX_ENABLE_TF32')!='0':pytest.skip('requires full float32')
    from dataclasses import asdict
    from wolfsymb_neural.learning import training,checkpoint as C
    arrays,_=T.supervise(row(),negatives=1)
    description={'id':'fixture','schema':'neural-multistep/1','identity':{'shape':asdict(F.Shape(nodes=512)),
                 'catalogue':'v2'},'promotion_blockers':['fixture']}
    monkeypatch.setattr(training,'load_dataset',lambda path:({'train':arrays,'validation':arrays},description))
    weights=M.initialize();parent=tmp_path/'parent';C.save(parent,weights)
    training.train(tmp_path,tmp_path/'fine',max_steps=0,initial_checkpoint=parent)
    actual,manifest,shape=C.load(tmp_path/'fine')
    assert shape.nodes==512 and manifest['training']['search_control']=='action_ranking/1'
    for key in weights:np.testing.assert_array_equal(actual[key],weights[key])
    C.save(parent,M.initialize(1))
    with pytest.raises(ValueError,match='resume identity'):
        training.train(tmp_path,tmp_path/'fine',max_steps=0,initial_checkpoint=parent)


def test_completed_preparation_is_immutable_and_checks_stored_tensors(tmp_path,monkeypatch):
    from types import SimpleNamespace
    from wolfsymb_neural.learning.checkpoint import write_tensors,sha
    rows=[dict(id=c*64,slot=c,family=c,group=c,keys={},inspiration={'motifs':[]}) for c in 'ab']
    roles={r['id']:r['split'] for r in T.partition(rows)['records']}
    monkeypatch.setattr(T,'source_rows',lambda path:(rows,{'fixture':True}))
    for row_ in rows:
        path=tmp_path/'cases'/f'{row_["id"]}.safetensors';write_tensors(path,{'root':np.array([0])})
        (path.with_suffix('.json')).write_text(json.dumps({'id':row_['id'],'split':roles[row_['id']],
            'tensor_sha256':sha(path),'shapes':{'root':[1]},'metadata':{'slot':row_['slot']}}))
    class EmptyPool:
        def __enter__(self):return self
        def __exit__(self,*a):pass
        def imap(self,*a):return iter(())
    monkeypatch.setattr(T.multiprocessing,'get_context',lambda _:SimpleNamespace(Pool=lambda _:EmptyPool()))
    first=T.prepare(tmp_path,tmp_path,workers=1);frozen=(tmp_path/'dataset.json').read_bytes()
    monkeypatch.setattr(T.multiprocessing,'get_context',lambda _:pytest.fail('completed dataset restarted workers'))
    assert T.prepare(tmp_path,tmp_path,workers=1)==first
    assert (tmp_path/'dataset.json').read_bytes()==frozen
    path.write_bytes(path.read_bytes()[:-1])
    with pytest.raises(ValueError,match='tensor checksum'):T.prepare(tmp_path,tmp_path,workers=1)
