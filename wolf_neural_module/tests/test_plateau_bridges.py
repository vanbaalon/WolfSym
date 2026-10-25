from dataclasses import asdict

import pytest

from wolfsymb_neural import Budget, kernel
from wolfsymb_neural.actions import execute
from wolfsymb_neural.check import verify
from wolfsymb_neural.errors import VerificationError
from wolfsymb_neural.learning.plateau_bridges import episodes, mine
from wolfsymb_neural.search.native import available, from_raw_action, native_limits


def event(sequence, kind, tick, **kwargs):
    return {'sequence':sequence,'kind':kind,'elapsed_seconds':tick,'source':'root',
            'action_id':'','operation':'','outcome':'','child':'','cost':0,**kwargs}


def test_plateau_requires_attempt_and_time_thresholds_and_strict_breakthrough():
    log=[event(0,'expand',0),event(1,'attempt',.01),event(2,'select',.1),
         event(3,'attempt',.11),event(4,'select',.2),event(5,'incumbent',.3,child='better',cost=70)]
    found=episodes(log,100,min_attempts=2,min_seconds=.05)
    assert len(found)==1 and found[0]['cut_sequence']==4
    assert found[0]['incumbent_cost']==100 and found[0]['endpoint_cost']==70
    assert found[0]['incumbent_digest']=='root'
    assert episodes(log[:4],100,min_attempts=2)==[]
    assert episodes(log,100,min_attempts=2,min_seconds=.4)==[]
    # A missing prefix event cannot be interpreted as a long unproductive search.
    broken=[*log[:4],{**log[4],'sequence':99},log[5]]
    assert episodes(broken,100,min_attempts=2)==[]
    with pytest.raises(ValueError):episodes(log,100,min_attempts=0)


def test_even_a_small_improvement_resets_plateau_measurement():
    log=[event(0,'expand',0),event(1,'attempt',.01),event(2,'select',.1),
         event(3,'incumbent',.11,child='tiny',cost=99),event(4,'attempt',.12),
         event(5,'incumbent',.13,child='better',cost=50)]
    assert episodes(log,100,min_attempts=1,min_seconds=.05,min_gain=.02)==[]


@pytest.mark.skipif(not available('v3'),reason='native v3 action fixture')
def test_bridge_rows_replay_and_retain_ancestry_and_unknown_masks():
    root=kernel.parse('((x+1)*(x+2)+(x+1)*(y+2))/(x+1)')
    budget=Budget(seconds=2,catalogue='v3',max_candidates=4,max_subsets=4)
    session=kernel.ws._core.neural.Session();raw,_=session.enumerate(root,native_limits(budget))
    selected=next(a for a in raw if a['target']==root and a['operation']=='factor')
    action=from_raw_action(selected,budget,kernel.conditions(root,budget))
    child=execute(root,action,budget=budget,conditions=kernel.conditions(root,budget))
    before,after=kernel.ws.leaf_count(root),kernel.ws.leaf_count(child)
    assert after<before
    source,digest=kernel.digest(root),kernel.digest(child)
    log=[event(0,'expand',0,source=source),event(1,'proposal',.01,source=source,action_id=action.id),
         event(2,'attempt',.02,source=source,action_id='unresolved'),event(3,'select',.1,source=source),
         event(4,'attempt',.11,source=source,action_id=action.id,operation=action.operation,
               target=action.target,subset=[],variable='',inner_op='',coeff_op=''),
         event(5,'result',.12,source=source,action_id=action.id,outcome='checked_child',child=digest),
         event(6,'incumbent',.13,source=source,child=digest,cost=after)]
    row={'id':'owned-root','component':'owned-family','split':'train','expression_cbor':kernel.encode(root),
         'provenance':{'external_expression_used':False,'source':'original_constructor'}}
    doc={'source_digest':source,'strategy':'b2','budget':asdict(budget),'complexity_before':before,
         'check':{'accepted':True},'stats':{'decision_trace':{'events':log,'omitted_events':0}}}
    result=mine(row,{'result':doc},min_attempts=1,min_seconds=.05,min_gain=0)
    assert result['episodes']==1 and len(result['bridges'])==1
    bridge=result['bridges'][0];teacher=bridge['teacher_row']
    assert teacher['split']=='train' and teacher['component']==row['component']
    assert bridge['decision_is_incumbent'] and bridge['unknown_alternatives_masked']
    assert bridge['checks']['endpoint']['samples']>=8
    assert teacher['teacher_continuation'][0]['after']==digest
    assert verify(root,child,budget=budget).accepted
    with pytest.raises(ValueError):mine({**row,'split':'validation'},{'result':doc})
    with pytest.raises(ValueError):mine({**row,'evaluation_only':True},{'result':doc})
    forged={**doc,'source_digest':'0'*64}
    with pytest.raises(VerificationError):mine(row,{'result':forged})
    # An already-running move is not a prospective frontier shortcut.
    early=[*log[:3],{**log[4],'sequence':3,'elapsed_seconds':.03},
           {**log[3],'sequence':4},*log[5:]]
    blocked=mine(row,{'result':{**doc,'stats':{'decision_trace':{'events':early}}}},min_attempts=1,min_seconds=.05,min_gain=0)
    assert not blocked['bridges'] and blocked['excluded']['in_flight_breakthrough']==1
