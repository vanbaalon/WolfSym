from dataclasses import replace
import numpy as np
import pytest
from wolfsymb_neural import kernel,Budget
from wolfsymb_neural.actions import execute
from wolfsymb_neural.contracts import Action
from wolfsymb_neural.errors import ResourceLimit,VerificationError
from wolfsymb_neural.learning import factoring_probe as F,path_context as X
from wolfsymb_neural.search.native import available
from test_typed_coverage import lineage


def test_pair_directions_require_both_observed_actions_and_retain_ties():
    cases=[{'id':str(i),'tensors':{},'provenance':{'source_root_id':'root','factoring_origin':'fixture'}} for i in range(4)]
    batch={'mask':np.array([[1,1,1],[1,1,1],[1,0,1],[1,1,1]],np.float32),
        'ns2_benefit':np.array([[.4,.1,.2],[.1,.4,.2],[.9,.1,.3],[.2,.2,.3]],np.float32)}
    counts,details=F.directions({'cases':cases},batch,.01)
    assert counts=={'root_factor':1,'numerator_factor':1,'near_tie':1}
    assert {d['case'] for d in details}=={'0','1','3'}


@pytest.fixture
def frame():
    if not available('v3'):pytest.skip('native context catalogue optional')
    b=Budget(seconds=2,catalogue='v3',max_depth=8,max_actions=512,max_states=128,max_candidates=8,max_subsets=8,max_terms=20000)
    expr=kernel.parse('(x^2-1)/(x-1)+(y^2-1)/(y-1)');guards=kernel.conditions(expr,b)
    row={'id':'c'*64,'split':'train','component':'focus','expression_cbor':kernel.encode(expr),
        'conditions':guards,'path_context':X.capture(expr,None,guards,b,{}),
        'provenance':{'source_root_id':'old-root','prefix_index':0,'teacher_lineage':lineage()}}
    evidence={'kind':'deterministic_b2','checkpoint':None,'path':'test','sha256':'b'*64}
    return row,b,evidence


def test_sources_skip_held_before_inspecting_context_or_lineage(frame):
    row,_,_=frame
    held={'id':'held','component':'focus','provenance':{'source_root_id':'held'}}
    result=F.sources([{'row':held},{'row':row}],{'roots':{'old-root':'train','held':'validation'}},'focus')
    assert result==[row]
    assert [(a['operation'],a['arguments']['inner_op']) for a in F.root_actions(row['path_context'])]==[
        ('factor',''),('num','factor'),('den','factor')]


def test_checked_fanout_keeps_original_root_and_charges_creation_step(frame):
    row,b,evidence=frame;record=F.make_fanout(row,b,evidence)
    assert len(record['attempts'])==3 and record['rows']
    for child in record['rows']:
        assert child['provenance']['source_root_id']=='old-root'
        assert child['path_context']['remaining_depth']==7 and child['path_context']['remaining_actions']==511
        segment=child['provenance']['student_segments'][-1];step=segment['trace'][0]
        value=execute(kernel.decode(row['expression_cbor']),Action.from_dict(step['action']),budget=b,conditions=row['conditions'])
        assert value==kernel.decode(child['expression_cbor']) and kernel.digest(value)==step['after']
        X.enumerate_panel(child,replace(b,max_depth=7,max_actions=511))
        assert len(F.panel(child,'fanout')['required_panel_actions'])==3


def test_disagreement_is_not_a_censored_negative_and_limits_are_censored(frame,monkeypatch):
    row,b,evidence=frame
    monkeypatch.setattr(F,'execute',lambda *args,**kwargs:kernel.decode(row['expression_cbor'])+1)
    with pytest.raises(VerificationError,match='disagrees'):F.make_fanout(row,b,evidence)
    def limited(*args,**kwargs):raise ResourceLimit('wall limit')
    monkeypatch.setattr(F,'execute',limited)
    result=F.make_fanout(row,b,evidence)
    assert not result['rows'] and all(a['status']=='censored' for a in result['attempts'])
