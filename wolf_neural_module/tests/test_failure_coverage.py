from copy import deepcopy
from dataclasses import asdict
import json
import pytest

from wolfsymb_neural import kernel, Budget
from wolfsymb_neural.learning.failure_coverage import visited_rows, require_train, read_observation, _roots
from wolfsymb_neural.search.native import available, search

TRACING = available() and hasattr(kernel.ws._core.neural.Session, 'decision_trace')


@pytest.mark.parametrize('row', [
    {'split':'validation','provenance':{'external_expression_used':False}},
    {'split':'train','evaluation_only':True,'provenance':{'external_expression_used':False}},
    {'split':'train','provenance':{'external_expression_used':True}},
    {'split':'train','provenance':{}},
])
def test_external_or_held_origins_cannot_be_mined(row):
    with pytest.raises(ValueError, match='TRAIN-only'):require_train(row)


@pytest.mark.skipif(not TRACING, reason='runtime 0.3.2 decision tracing')
def test_nonincumbent_growth_detour_is_reconstructed_and_checked():
    e=kernel.parse('(x+y)^3')
    b=Budget(seconds=10,catalogue='v3',max_actions=1,max_candidates=4,max_subsets=4)
    session=kernel.ws._core.neural.Session();session.search_profile('audit-lazy');session.decision_trace(4096,1<<20,True)
    session.pending_oracle([{'source':e,'target':e,'operation':'expand','subset':[],
                            'variable':None,'inner_op':'','coeff_op':''}])
    result=search(e,budget=b,session=session)
    assert result.value==e and result.trace==()
    row={'id':'1'*64,'split':'train','component':'test-owned','expression_cbor':kernel.encode(e),
         'conditions':kernel.conditions(e,b),'provenance':{'external_expression_used':False}}
    envelope={'result':result.to_dict()}
    rows=visited_rows(row,envelope)
    assert rows and any(r['provenance']['temporary_growth'] for r in rows)
    assert all(r['split']=='train' and r['component']==row['component'] for r in rows)
    assert all(r['provenance']['student_segments'][0]['trace'] for r in rows)
    corrupted=deepcopy(envelope)
    attempt=next(r for r in corrupted['result']['stats']['decision_trace']['events'] if r['kind']=='attempt')
    attempt['target']='a'*64
    with pytest.raises(Exception,match='action identity'):visited_rows(row,corrupted)


def test_compressed_observation_size_bound_and_read(tmp_path):
    import gzip
    path=tmp_path/'case.json.gz';path.write_bytes(gzip.compress(b'{"test": true}',mtime=0))
    assert read_observation(path)=={'test':True}


def test_missing_trace_supplies_no_fabricated_states():
    row={'split':'train','provenance':{'external_expression_used':False}}
    assert visited_rows(row,{'result':{'stats':{'decision_trace':None}}})==[]


def test_capture_filter_keeps_original_train_roots_and_ancestry(monkeypatch):
    from wolfsymb_neural.learning import controller_data as D
    rows=[]
    for i,version in enumerate(('old','new','new','new')):
        rows.append({'id':str(i)*64,'split':'train','component':str(i%2),
            'expression_cbor':kernel.encode(kernel.parse(f'x^2+{i+1}*x')),
            'provenance':{'source':'original_constructor','constructor_version':version,'external_expression_used':False}})
    rows[-1]['provenance']['student_segments']=[{'trace':[]}]
    monkeypatch.setattr(D,'rows_from_view',lambda _:iter(rows))
    selected=_roots('unused',128,'new')
    assert {r['id'] for r in selected}=={'1'*64,'2'*64}
    assert len(_roots('unused',1,'new'))==1
    assert _roots('unused',128,'missing')==[]


@pytest.mark.skipif(not TRACING,reason='runtime decision tracing')
def test_queue_supply_replays_nonincumbent_growth_and_binds_original_capture(tmp_path,monkeypatch):
    import gzip
    from wolfsymb_neural.learning import failure_coverage as F,controller_data as D
    from wolfsymb_neural.learning.checkpoint import sha
    e=kernel.parse('(x+y)^3');b=Budget(seconds=10,catalogue='v3',max_actions=1,max_candidates=4,max_subsets=4)
    session=kernel.ws._core.neural.Session();session.search_profile('audit-lazy');session.decision_trace(4096,1<<20,True)
    session.pending_oracle([{'source':e,'target':e,'operation':'expand','subset':[],
                            'variable':None,'inner_op':'','coeff_op':''}])
    document=search(e,budget=b,session=session).to_dict()
    row={'id':'1'*64,'split':'train','component':'test-owned','expression_cbor':kernel.encode(e),
         'conditions':kernel.conditions(e,b),'provenance':{'external_expression_used':False}}
    dataset=tmp_path/'base';dataset.mkdir();(dataset/'dataset.json').write_text('{}')
    monkeypatch.setattr(D,'load',lambda _:({},{'id':'base-id'}))
    monkeypatch.setattr(D,'rows_from_view',lambda _:iter([row]))
    capture=tmp_path/'capture';capture.mkdir();artifact=capture/'trace.json.gz'
    artifact.write_bytes(gzip.compress(json.dumps({'envelope':{'result':document}}).encode(),mtime=0))
    records=[{'case':row['id'],'method':m,'traced':False,'block':0,'seconds':1,'before':5,'after':5} for m in ('neural','b2')]
    records.append({'case':row['id'],'method':'neural','traced':True,'block':0,'seconds':1,'worker_completed':True,
                    'trace_events':1,'trace_omitted':0,'key':'trace','artifact':artifact.name,'sha256':sha(artifact)})
    (capture/'roots.json').write_text(json.dumps([row]))
    report={'status':'complete','identity':{'dataset_id':'base-id','kernel':kernel.provenance()},'observations':records}
    (capture/'report.json').write_text(json.dumps(report))
    result=F.queues(dataset,capture,tmp_path/'queues',seconds=10,maximum=4)
    assert result['queue_sizes']=={'failure':0,'uniform':1,'detour':1} and result['growth_states']==1
    assert F.queues(dataset,capture,tmp_path/'queues',seconds=10,maximum=4)==result
    checkpoint=tmp_path/'queues/roots'/(row['id']+'.json');body=json.loads(checkpoint.read_text())
    body['record']['states'][0]['component']='corrupt';checkpoint.write_text(json.dumps(body))
    with pytest.raises(ValueError,match='checkpoint corrupted'):F.queues(dataset,capture,tmp_path/'queues',seconds=10,maximum=4)
    report['identity']['dataset_id']='wrong';(capture/'report.json').write_text(json.dumps(report))
    with pytest.raises(ValueError,match='mismatch'):F.queues(dataset,capture,tmp_path/'other',seconds=10)
