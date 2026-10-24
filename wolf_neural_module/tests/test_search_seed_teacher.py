"""Owned-seed admission, ancestry isolation and checked censored supervision."""
import copy
import gzip
import json
from dataclasses import asdict
from pathlib import Path
import pytest
np=pytest.importorskip('numpy')
from wolfsymb_neural import kernel,Budget
from wolfsymb_neural.actions import enumerate_actions,execute
from wolfsymb_neural.errors import ResourceLimit
from wolfsymb_neural.learning import search_seed_teacher as T
from wolfsymb_neural.learning.features import Shape
from wolfsymb_neural.serialization import digest_json


def row(name,component=None,mechanisms=(),related=(),canonical=None):
    return {'id':name*64,'seed_id':name,'family':name,'keys':{'canonical_key':canonical,'renaming_key':None},
        'ancestry':{'component':component or name,'shared_mechanisms':list(mechanisms),
                    'related_existing_lineages':list(related)},'overlap':{}}


def test_partition_binds_actual_mechanisms_and_excludes_entire_test_component():
    rows=[row('a',mechanisms=['solver']),row('b',mechanisms=['solver'],related=[['held','test','same_construction']]),
          row('c',canonical='equivalent'),row('d',canonical='equivalent'),row('e'),row('f')]
    roles=T.partition(rows);splits={r['family']:r['split'] for r in roles['records']}
    assert splits['a']==splits['b']=='excluded' and splits['c']==splits['d']
    assert T.partition(list(reversed(rows)))==roles


def test_prior_validation_component_cannot_train():
    rows=[row('a',mechanisms=['solver'],related=[['older','validation','special_case']]),row('b',mechanisms=['solver']),row('c'),row('d')]
    splits={r['family']:r['split'] for r in T.partition(rows)['records']}
    assert splits['a']==splits['b']=='validation' and set(splits.values())=={'train','validation'}


def test_validation_has_three_independent_components_when_available():
    roles=T.partition([row(name) for name in 'abcdefghij'])
    assert len({r['component'] for r in roles['records'] if r['split']=='validation'})>=3


def fixture():
    source=kernel.parse('(x^2-1)/(x-1)');budget=Budget(catalogue='v2');conditions=kernel.conditions(source,budget)
    action=next(a for a in enumerate_actions(source,budget=budget,conditions=conditions)[0]
                if a.operation=='cancel' and a.target==kernel.digest(source))
    child=execute(source,action,budget=budget,conditions=conditions)
    r=row('a');r.update(expression_cbor=kernel.encode(source),digest=kernel.digest(source),
        constructor={'key':'fixture'},domain={'construction_divisors':[],'kernel_conditions':conditions},
        size={'leaves':kernel.ws.leaf_count(source),'stratum':'fixture'})
    d={'seed_id':'a','family':'a','initial_leaves':kernel.ws.leaf_count(source),'best_found_cbor':kernel.encode(child),
       'best_found_digest':kernel.digest(child),'steps':[{'action':action.to_dict(),'after':kernel.digest(child),
             'leaves_before':kernel.ws.leaf_count(source),'leaves_after':kernel.ws.leaf_count(child)}],
       'checks':{'exact_kernel':{'accepted':True},'trace_replay':'passed'}}
    return source,r,d


def test_unresolved_teacher_is_not_a_stop_example():
    _,r,d=fixture();d['steps']=[]
    with pytest.raises(ResourceLimit,match='stop is unknown'):T.trajectory(r,d)
    d['steps']=[{}];d['checks']['exact_kernel']['accepted']=False
    with pytest.raises(ResourceLimit,match='unresolved'):T.trajectory(r,d)


def test_owned_regeneration_replay_masks_and_terminal_censoring(monkeypatch):
    from wolfsymb_neural.data import search_seed_families as F
    source,r,d=fixture()
    monkeypatch.setattr(F,'candidate',lambda *args:{'build':lambda:(source,None)})
    result=T.supervise((r,d,asdict(Shape(nodes=512)),1))
    assert 'arrays' in result,result
    arrays=result['arrays'];metadata=result['metadata']
    assert len(arrays['root'])==1 and metadata['terminal_frames_excluded']
    assert not arrays['policy_target'][arrays['policy_mask']==0].any()
    assert metadata['counterfactuals_checked']>=1 and np.isfinite(arrays['cost_target']).all()
    bad=copy.deepcopy(d);bad['steps'][0]['after']='0'*64
    assert 'quarantine' in T.supervise((r,bad,asdict(Shape(nodes=512)),1))
    monkeypatch.setattr(F,'candidate',lambda *args:{'build':lambda:(kernel.parse('999'),None)})
    assert 'quarantine' in T.supervise((r,d,asdict(Shape(nodes=512)),1))


def test_current_native_teacher_replays_regenerated_owned_source(monkeypatch):
    from types import SimpleNamespace
    from wolfsymb_neural.data import search_seed_families as F
    from wolfsymb_neural.search.native import available
    if not available():pytest.skip('optional native teacher')
    source,r,_=fixture()
    monkeypatch.setattr(F,'candidate',lambda *args:{'build':lambda:(source,SimpleNamespace(guards={}))})
    result=T._teach_case((r,asdict(Budget(catalogue='v2',seconds=1,max_actions=8,max_states=3,max_depth=4))))
    assert result['checks']['trace_replay']=='passed' and result['checks']['guarded_endpoint_points']==8
    r['digest']='0'*64
    assert 'quarantine' in T._teach_case((r,asdict(Budget(catalogue='v2'))))


def test_completed_preparation_never_restarts_and_rejects_corrupt_tensors(tmp_path,monkeypatch):
    from types import SimpleNamespace
    rows=[row('a'),row('b')]
    monkeypatch.setattr(T,'read_export',lambda *args:(rows,{r['seed_id']:{} for r in rows},{'fixture':True}))
    class Results:
        def __init__(self,args):self.values=iter(args)
        def next(self,timeout):
            r,*_=next(self.values)
            return {'id':r['id'],'arrays':{'root':np.array([0],np.int32)},'metadata':{'slot':r['seed_id']}}
    class Pool:
        def __enter__(self):return self
        def __exit__(self,*args):pass
        def imap(self,fn,args):return Results(args)
    monkeypatch.setattr(T.multiprocessing,'get_context',lambda *args:SimpleNamespace(Pool=lambda *args:Pool()))
    output=tmp_path/'derived';first=T.prepare(tmp_path,output,workers=1)
    frozen=(output/'dataset.json').read_bytes()
    monkeypatch.setattr(T.multiprocessing,'get_context',lambda *args:pytest.fail('completed job restarted'))
    assert T.prepare(tmp_path,output,workers=1)==first and (output/'dataset.json').read_bytes()==frozen
    next((output/'cases').glob('*.safetensors')).write_bytes(b'corrupt')
    with pytest.raises(ValueError,match='tensor differs'):T.prepare(tmp_path,output,workers=1)


def test_export_rejects_external_marker_and_changed_bytes(tmp_path,monkeypatch):
    from wolfsymb_neural.learning.checkpoint import sha
    identity={'kernel':kernel.provenance(),'sources':{}}
    (tmp_path/'identity.json').write_text(json.dumps(identity));out=tmp_path/'export';out.mkdir()
    r=row('a');r.update(schema='search-seed/1',purpose='external_textbook_practice',split='unassigned',
                       training_admitted=False,category='construction',constructor={'module':'wolfsymb_neural.data.search_seed_families'})
    r.pop('id');r['id']=digest_json(r)
    for name,records in [('seeds.jsonl.gz',[r]),('diagnostics.jsonl.gz',[])]:
        (out/name).write_bytes(gzip.compress(''.join(json.dumps(x)+'\n' for x in records).encode(),mtime=0))
    manifest={'schema':'search-seed-manifest/1','identity':identity,'resume_identity':digest_json(identity),'records':1,
              'files':{name:{'sha256':sha(out/name)} for name in ['seeds.jsonl.gz','diagnostics.jsonl.gz']}}
    (out/'manifest.json').write_text(json.dumps(manifest))
    with pytest.raises(ValueError,match='owned original'):T.read_export(tmp_path)
    (out/'seeds.jsonl.gz').write_bytes(b'changed')
    with pytest.raises(ValueError,match='checksum'):T.read_export(tmp_path)
