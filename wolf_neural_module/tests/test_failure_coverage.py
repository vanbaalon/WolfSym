from copy import deepcopy
from dataclasses import asdict
import json
import pytest

from wolfsymb_neural import kernel, Budget
from wolfsymb_neural.learning.failure_coverage import visited_rows, require_train, read_observation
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
