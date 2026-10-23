"""Learning invariants, numerical parity, masks, safe checkpoints and checked search."""
import json
import os
from pathlib import Path
import struct
import pytest
np = pytest.importorskip('numpy')
from wolfsymb_neural import kernel,Budget,Goal,simplify
from wolfsymb_neural.actions import enumerate_actions
from wolfsymb_neural.check import replay
from wolfsymb_neural.contracts import Action,ActionArguments,ACTION_V2
from wolfsymb_neural.errors import ResourceLimit
from wolfsymb_neural.learning import features as F,model as M,checkpoint as C
from wolfsymb_neural.learning.teacher import supervise
from wolfsymb_neural.learning.training import losses


def sample(text='(x^2-1)/(x-1)'):
    expr=kernel.parse(text);actions,_=enumerate_actions(expr,budget=Budget(max_candidates=8),root_only=True)
    return expr,actions,F.batch([F.encode(expr,actions)])


def test_architecture_and_finite_outputs():
    _,actions,b=sample();p=M.initialize(0);out=M.forward(p,b)
    assert sum(x.size for x in p.values())==462517
    assert out['policy'].shape==(1,32) and out['value'].shape==(1,17) and out['cost'].shape==(1,32,2)
    assert all(np.isfinite(x).all() for x in out.values())
    assert np.all(out['policy'][0,len(actions):]==-1e9)


def test_name_free_features_and_candidate_scores():
    _,a,b=sample('(x+y)^2/(x-y)');_,c,d=sample('(v+u)^2/(v-u)')
    out=M.forward(M.initialize(),b);other=M.forward(M.initialize(),d)
    assert [x.operation for x in a]==[x.operation for x in c]
    for key in out:np.testing.assert_allclose(out[key],other[key],atol=1e-5,rtol=1e-4)


def test_designated_variable_is_a_structural_feature():
    expr,a,_=sample('x+y');b=F.encode(expr,a,designated=kernel.ws.symbol('x'))
    assert b['variable'][:,3].sum()==1
    assert F.encode(expr,a)['variable'][:,3].sum()==0


def test_permuted_commutative_input_and_graph_bounds():
    x,a,b=sample('x+y+z');y,c,d=sample('z+x+y')
    for key in b:np.testing.assert_array_equal(b[key],d[key])
    with pytest.raises(ResourceLimit):F.encode(x,a,shape=F.Shape(nodes=1))
    with pytest.raises(ValueError):F.encode(kernel.parse('x+z'),a)


def test_subset_aggregation_corresponds_under_renaming():
    p=M.initialize()
    def build(text,left,right):
        expr=kernel.parse(text);sub=tuple(i for i,t in enumerate(expr.args) if t in (kernel.parse(left),kernel.parse(right)))
        assert len(sub)==2
        act=Action(kernel.digest(expr),kernel.digest(expr),'merge_terms',ACTION_V2,
                   ActionArguments(subset=sub,inner_op='together'),'0'*64)
        return F.batch([F.encode(expr,[act])])
    a=build('x+2*y+3*z','x','2*y');b=build('v+2*u+3*t','v','2*u')
    for k,v in M.forward(p,a).items():np.testing.assert_allclose(v,M.forward(p,b)[k],atol=1e-5,rtol=1e-4)


def test_checkpoint_roundtrip_and_mlx_interoperability(tmp_path):
    p=M.initialize();manifest=C.save(tmp_path,p);loaded,meta,shape=C.load(tmp_path)
    assert meta==manifest
    for k in p:np.testing.assert_array_equal(p[k],loaded[k])
    mx=pytest.importorskip('mlx.core');values=mx.load(str(tmp_path/manifest['weights']))
    for k in p:np.testing.assert_array_equal(p[k],np.asarray(values[k]))


def test_checkpoint_rejects_nonfinite_and_tampering(tmp_path):
    p=M.initialize();p['a0.b'][0]=np.nan
    with pytest.raises(ValueError,match='non-finite'):C.save(tmp_path,p)
    manifest=C.save(tmp_path,M.initialize());path=tmp_path/manifest['weights']
    raw=bytearray(path.read_bytes());raw[-1]^=1;path.write_bytes(raw)
    with pytest.raises(ValueError,match='checksum'):C.load(tmp_path)


@pytest.mark.parametrize('raw',[b'bad',struct.pack('<Q',1<<40)+b'{}',struct.pack('<Q',13)+b'{"x":1,"x":2}'])
def test_safetensors_invalid_headers_are_rejected(tmp_path,raw):
    path=tmp_path/'bad.safetensors';path.write_bytes(raw)
    with pytest.raises((ValueError,KeyError)):C.read_tensors(path,{})


def test_quantized_deterministic_ties_and_nonfinite():
    _,a,_=sample();order=M.ranking(np.zeros(len(a),np.float32),a)
    assert [a[i].id for i in order]==sorted(x.id for x in a)
    with pytest.raises(ValueError):M.ranking(np.full(len(a),np.nan),a)


def test_teacher_checks_endpoints_and_masks():
    row,receipt=supervise(kernel.parse('(x^2-1)/(x-1)'))
    assert np.isclose(row['policy_target'].sum(),1)
    for attempt in receipt['attempts']:
        if attempt['status']=='checked':
            assert attempt['check']['accepted'] and attempt['endpoint']['points']==8
    assert np.all(row['policy_target'][row['policy_mask']==0]==0)


def test_numpy_mlx_all_heads_and_finite_gradients():
    mx=pytest.importorskip('mlx.core')
    if os.environ.get('MLX_ENABLE_TF32')!='0':pytest.skip('run numerical tests with MLX_ENABLE_TF32=0')
    row,_=supervise(kernel.parse('(x^2-1)/(x-1)'));b=F.batch([row]);p=M.initialize()
    x={k:mx.array(v) for k,v in b.items()};w={k:mx.array(v) for k,v in p.items()};depth=int(b['level'].max())
    a=M.forward(p,b);out=M.forward(w,x,xp=mx,max_depth=depth)
    for k in a:np.testing.assert_allclose(a[k],np.asarray(out[k]),atol=1e-5,rtol=1e-4)
    value,grads=mx.value_and_grad(lambda q:losses(q,x,xp=mx,max_depth=depth))(w)
    assert np.isfinite(float(value)) and all(np.isfinite(np.asarray(g)).all() for g in grads.values())


def test_unresolved_actions_do_not_enter_policy_loss(monkeypatch):
    row,_=supervise(kernel.parse('(x^2-1)/(x-1)'));row['policy_mask'][0]=0;row['policy_target'][0]=0
    row['policy_target']/=row['policy_target'].sum();b=F.batch([row]);p=M.initialize()
    first=losses(p,b)
    output=M.forward(p,b);output['policy'][0,0]=1e6
    monkeypatch.setattr(M,'forward',lambda *a,**k:output)
    assert np.isfinite(first) and losses(p,b)==first


def test_checked_neural_search_and_invalid_checkpoint_fallback(tmp_path,capsys):
    C.save(tmp_path,M.initialize());expr=kernel.parse('(x^2-1)/(x-1)');budget=Budget(seconds=2,max_actions=16,max_candidates=8)
    result=simplify(expr,strategy='neural',model=tmp_path,budget=budget)
    assert result.check.accepted and replay(result.to_dict())==result.value
    assert result.to_dict()['model_digest'] and result.stats.network_seconds>0
    fallback=simplify(expr,strategy='neural',model=tmp_path/'missing',budget=budget)
    assert fallback.check.accepted and 'incompatible_checkpoint' in fallback.fallback_reason
    assert fallback.stats.elapsed_seconds>=fallback.checkpoint_loading_seconds
    assert not fallback.search_complete
    from wolfsymb_neural.cli import main
    assert main(['simplify','(x^2-1)/(x-1)','--strategy','neural','--model',str(tmp_path),
                 '--max-candidates','8','--max-actions','16','--json'])==0
    document=json.loads(capsys.readouterr().out)
    assert document['model_digest'] and document['check']['accepted']
    assert replay(document)==kernel.decode(document['output_cbor'])


def test_zero_budget_and_untrained_goal_fallback(tmp_path):
    C.save(tmp_path,M.initialize());expr=kernel.parse('(x^2-1)/(x-1)')
    result=simplify(expr,strategy='neural',model=tmp_path,budget=Budget(seconds=0))
    assert result.value==expr and result.stats.actions_attempted==0
    other=simplify(expr,strategy='neural',model=tmp_path,goal=Goal(required_form='common_denominator_factored'),budget=Budget(seconds=1,max_actions=8))
    assert other.check.accepted and other.fallback_reason
    from time import monotonic
    from wolfsymb_neural.learning.search import search
    aged=search(expr,model=tmp_path,budget=Budget(seconds=1),_started=monotonic()-2)
    assert aged.stats.actions_attempted==0 and aged.stats.elapsed_seconds>=2
    with pytest.raises(ValueError,match='native neural'):simplify(expr,strategy='neural',model=tmp_path,backend='native')


def test_resident_policy_cache_is_bounded_owning_and_resettable(tmp_path,monkeypatch):
    from wolfsymb_neural.learning import inference as I
    C.save(tmp_path,M.initialize());policy=I.NeuralPolicy(tmp_path,cache_entries=1)
    expr,actions,_=sample();calls=[];original=I.forward
    def counted(*a,**k):calls.append(1);return original(*a,**k)
    monkeypatch.setattr(I,'forward',counted)
    kwargs={'goal':Goal(),'budget':Budget(),'conditions':()}
    first=policy.rank(expr,actions,**kwargs);assert policy.rank(expr,actions,**kwargs)==first
    assert len(calls)==1 and len(policy._scores)==1
    kwargs['budget']=Budget(seconds=2);policy.rank(expr,actions,**kwargs)
    assert len(calls)==2 and len(policy._scores)==1
    assert next(iter(policy._scores))[0]==expr
    policy.clear();assert not policy._scores


def test_nonfinite_runtime_scores_fall_back_inside_same_search(tmp_path,monkeypatch):
    from wolfsymb_neural.learning import inference as I
    C.save(tmp_path,M.initialize());calls=[]
    def bad(*args,**kwargs):calls.append(1);return {'policy':np.full((1,32),np.nan,np.float32)}
    monkeypatch.setattr(I,'forward',bad)
    result=simplify(kernel.parse('(x^2-1)/(x-1)'),strategy='neural',model=tmp_path,
                    budget=Budget(seconds=1,max_actions=16,max_candidates=8))
    assert result.check.accepted and replay(result.to_dict())==result.value
    assert len(calls)==1 and 'non-finite' in result.fallback_reason
    assert result.stats.actions_attempted<=16


def test_training_resume_restores_optimizer_rng_and_sampler(tmp_path,monkeypatch):
    mx=pytest.importorskip('mlx.core')
    if os.environ.get('MLX_ENABLE_TF32')!='0':pytest.skip('requires full float32 process')
    from dataclasses import asdict
    from wolfsymb_neural.learning import training as T
    shape=F.Shape(nodes=16,actions=32)
    a,_=supervise(kernel.parse('(x^2-1)/(x-1)'),shape=shape)
    b,_=supervise(kernel.parse('1/(x-1)+1/(x+1)'),shape=shape)
    data={'train':F.batch([a,b]),'validation':F.batch([b])}
    description={'id':'test-only','identity':{'shape':asdict(shape)},'promotion_blockers':['test-only']}
    monkeypatch.setattr(T,'load_dataset',lambda path:(data,description))
    T.train(tmp_path,tmp_path/'resume',epochs=2,batch_size=1,max_steps=1)
    T.train(tmp_path,tmp_path/'resume',epochs=2,batch_size=1,max_steps=1)
    T.train(tmp_path,tmp_path/'full',epochs=2,batch_size=1,max_steps=2)
    p,a,_=C.load(tmp_path/'resume');q,b,_=C.load(tmp_path/'full')
    for key in ('step','epoch','position','order','rng'):
        assert a['training'][key]==b['training'][key]
    for key,value in M.forward(p,data['validation']).items():
        np.testing.assert_allclose(value,M.forward(q,data['validation'])[key],atol=1e-5,rtol=1e-4)


def test_teacher_never_opens_test_shard_and_excludes_test_ancestry(tmp_path):
    import gzip
    from wolfsymb_neural.learning.teacher import prepare,load_dataset
    corpus=tmp_path/'corpus';corpus.mkdir();shards={}
    def row(ident,split,template,ancestry,text):
        return {'id':ident,'split':split,'purpose':'synthetic_research','template':template,
                'relationship_group':ancestry,'family_id':ident,'expression_cbor':kernel.encode(kernel.parse(text))}
    records={'train':[row('a','train','train_mechanism','train_ancestry','(x^2-1)/(x-1)')],
             'validation':[row('b','validation','quadratic_spectral_sum','irreducible_spectra','x^2+1'),
                           row('c','validation','z_valid','val_ancestry','x^2+3*x+2')]}
    for split,rows in records.items():
        path=corpus/(split+'.gz');path.write_bytes(gzip.compress(('\n'.join(json.dumps(r) for r in rows)+'\n').encode()))
        shards[split]={'path':path.name,'sha256':C.sha(path)}
    shards['test']={'path':'DO_NOT_OPEN_THIS_MISSING_FILE','sha256':'not-read'}
    (corpus/'manifest.json').write_text(json.dumps({'schema':'benchmark-input-freeze/2','corpus_id':'unit-fixture','shards':shards}))
    reservation=tmp_path/'protected.json';reservation.write_text(json.dumps({'identity':{'registry':{'templates':[
        {'id':'repeated_irreducible','split':'test','relationship_group':'repeated_quadratic'}]}}}))
    result=prepare(corpus,tmp_path/'output',train=1,validation=1,reservation_manifests=[reservation])
    assert result['records']['validation'][0]['source_id']=='c'
    assert not result['test_shard_opened']
    assert any(r['source_id']=='b' and r['reason']=='protected_frozen_test_lineage' for r in result['rejections'])
    data,_=load_dataset(tmp_path/'output');assert len(data['train']['root'])==1
