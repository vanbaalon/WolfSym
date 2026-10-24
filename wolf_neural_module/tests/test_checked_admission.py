from dataclasses import replace
import time
import pytest

from wolfsymb_neural import kernel, Budget, Goal
from wolfsymb_neural.check import replay
from wolfsymb_neural.errors import VerificationError, ResourceLimit
from wolfsymb_neural.search._admission import CheckedIncumbent
from wolfsymb_neural.search.native import available, search
from wolfsymb_neural.learning.deadline import DeadlineSolver


def test_serialized_flag_or_unissued_record_is_not_evidence():
    with pytest.raises(VerificationError, match='unissued'):
        CheckedIncumbent('{"verified":true}').document(None, None, None, deadline=time.monotonic()+10, source_conditions=[])


@pytest.mark.skipif(not available(),reason='optional native search')
def test_issued_evidence_is_bound_and_tampering_does_not_bypass_checks():
    source=kernel.parse('(x^2-1)/(x-1)');budget=Budget(seconds=10,catalogue='v3',max_actions=12,max_candidates=4)
    records=[]
    result=search(source,budget=budget,_checked_incumbent_callback=records.append)
    assert records and result.stats.independent_check_calls==1
    record=records[-1];conditions=kernel.conditions(source,budget)
    args=dict(deadline=time.monotonic()+10,source_conditions=conditions)
    document=record.document(source,budget,Goal(),**args)
    assert replay(document)==kernel.decode(document['output_cbor'])
    assert {g['digest'] for g in conditions}<={g['digest'] for g in document['conditions']}
    with pytest.raises(VerificationError,match='unissued'):
        replace(record).document(source,budget,Goal(),**args)
    with pytest.raises(VerificationError,match='binding'):
        record.document(kernel.parse('x+3'),budget,Goal(),**args)
    with pytest.raises(VerificationError,match='binding'):
        record.document(source,replace(budget,max_actions=13),Goal(),**args)
    with pytest.raises(VerificationError,match='binding'):
        record.document(source,budget,Goal(measure='dag_size'),**args)
    with pytest.raises(VerificationError,match='binding'):
        record.document(source,budget,Goal(),deadline=time.monotonic()+10,source_conditions=[])
    with pytest.raises(ResourceLimit,match='late'):
        record.document(source,budget,Goal(),deadline=0,source_conditions=conditions)
    object.__setattr__(record,'payload',record.payload+' ')
    with pytest.raises(VerificationError,match='binding'):
        record.document(source,budget,Goal(),**args)


@pytest.mark.skipif(not available(),reason='optional native search')
def test_opt_in_isolated_handoff_uses_one_independent_check():
    with DeadlineSolver(profile='audit-lazy',reuse_admission=True) as solver:
        out=solver.solve_resident(kernel.parse('(x^2-1)/(x-1)'),budget=Budget(seconds=2,catalogue='v3',max_actions=12,max_candidates=4))
        assert out['worker_completed'] and out['snapshots_admitted']>=1
        stats=out['result']['stats']
        assert stats['independent_check_calls']==1 and stats['callback_check_calls']==0
        assert stats['admission_handoff_calls']>=1
        replay(out['result'])


def test_handoff_option_is_explicit_and_typed():
    assert DeadlineSolver().reuse_admission is False
    with pytest.raises(ValueError):DeadlineSolver(reuse_admission=1)
