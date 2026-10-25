from dataclasses import replace
import pytest

from wolfsymb_neural import Budget, kernel
from wolfsymb_neural.actions import domain_digest
from wolfsymb_neural.contracts import Action
from wolfsymb_neural.errors import ResourceLimit, VerificationError
from wolfsymb_neural.learning.frontier_context import frontier_at, audit_bridge, attach_panel, enumerate_panel
from wolfsymb_neural.learning.plateau_bridges import mine
from wolfsymb_neural.search.native import available, from_raw_action, native_limits, search
from wolfsymb_neural.serialization import digest_json


def event(i, kind, *, source='s', action='', **kw):
    return {'sequence': i, 'kind': kind, 'source': source, 'action_id': action,
            'elapsed_seconds': i / 100, 'outcome': '', 'priority': 0, **kw}


def test_frontier_uses_preselection_queue_and_retains_other_sources():
    events = [event(0, 'expand'), event(1, 'enumerate'),
              event(2, 'proposal', action='a', priority=5),
              event(3, 'expand', source='other'), event(4, 'enumerate', source='other'),
              event(5, 'proposal', source='other', action='b', priority=2),
              event(6, 'select', source='other', action='b'),
              event(7, 'attempt', source='other', action='b'),
              event(8, 'select', action='a')]
    first = frontier_at(events, 6)
    assert [e['action_id'] for e in first['pending']] == ['b', 'a']
    second = frontier_at(events, 8)
    assert [e['action_id'] for e in second['pending']] == ['a']
    assert second['attempts_consumed'] == 1
    # A later success does not retroactively make an action available.
    assert frontier_at([*events, event(9, 'proposal', action='future')], 8) == second


def test_frontier_admission_eviction_bounds_and_missing_events():
    events = [event(0, 'expand'), event(1, 'enumerate'), event(2, 'proposal', action='a'),
              event(3, 'proposal', action='b'), event(4, 'evict', action='a'),
              event(5, 'proposal', action='c'), event(6, 'discard', action='c'),
              event(7, 'select', action='b')]
    assert [e['action_id'] for e in frontier_at(events, 7, max_pending=1)['pending']] == ['b']
    with pytest.raises(ResourceLimit): frontier_at(events, 7, max_bytes=1)
    with pytest.raises(ResourceLimit): frontier_at(events[:4] + [event(4, 'select', action='b')], 4, max_pending=1)
    with pytest.raises(VerificationError): frontier_at([{**e, 'sequence': 9} if i == 2 else e for i, e in enumerate(events)], 7)
    with pytest.raises(VerificationError): frontier_at([{**e, 'action_id': 'absent'} if i == 4 else e for i, e in enumerate(events)], 7)
    with pytest.raises(ValueError): frontier_at(events, 4)
    with pytest.raises(ValueError): frontier_at([*events[:7], event(7, 'guidance'), event(8, 'select', action='b')], 8)
    with pytest.raises(VerificationError): frontier_at([{**e, 'elapsed_seconds': float('nan')} if i == 2 else e for i, e in enumerate(events)], 7)


def contextual_native():
    return available('v3') and kernel.ws._core.neural.capabilities().get('candidate_context') == 'native-candidate-context/1'


@pytest.mark.skipif(not contextual_native(), reason='native candidate context optional')
def test_python_enumeration_accepts_recent_context_without_changing_defaults():
    root = kernel.parse('(x^2+y+z)^4+(y-1)^2')
    small = kernel.parse('(y-1)^2')
    budget = Budget(seconds=30, catalogue='v3', max_candidates=2, max_subsets=2)
    session = kernel.ws._core.neural.Session(); session.search_profile('audit-lazy')
    limits = native_limits(budget)
    plain, complete = session.enumerate(root, limits)
    explicit, same = session.enumerate(root, limits, recent=[])
    assert complete == same and plain == explicit
    changed, _ = session.enumerate(root, limits, recent=[small])
    assert any(a['target'] == small for a in changed)
    assert [from_raw_action(a, budget).id for a in plain] != [from_raw_action(a, budget).id for a in changed]
    with pytest.raises(ValueError): session.enumerate(root, limits, recent=[kernel.parse('unrelated')])
    with pytest.raises(ValueError): session.enumerate(root, limits, recent=[small, small])
    other = kernel.ws.context(characteristic=0, neural_test='foreign')
    foreign = (kernel.ws.symbol('y', context=other)-1)**2
    with pytest.raises(ValueError): session.enumerate(root, limits, recent=[foreign])
    session.clear()
    again, _ = session.enumerate(root, limits, recent=[small])
    assert changed == again


@pytest.mark.skipif(not contextual_native(), reason='native candidate context optional')
def test_captured_bridge_context_replays_and_checks_live_panel():
    root = kernel.parse('(x+y)^3+(x^2-1)/(x-1)')
    budget = Budget(seconds=30, catalogue='v3', max_actions=48, max_candidates=4, max_subsets=4)
    session = kernel.ws._core.neural.Session(); session.search_profile('audit-lazy', 512)
    session.decision_trace(10000, 8 << 20)
    document = search(root, budget=budget, session=session).to_dict()
    row = {'id': 'context-fixture', 'component': 'context-fixture-family', 'split': 'train',
           'expression_cbor': kernel.encode(root), 'provenance': {'external_expression_used': False}}
    bridges = mine(row, {'result': document}, min_attempts=1, min_seconds=0, min_gain=0)['bridges']
    assert bridges
    for bridge in bridges:
        audit = audit_bridge(bridge, document)
        assert audit['covered'] and audit['context_origin'] == 'captured'
        assert not audit['missing_observed_actions'] and audit['observed_order_matches']
        assert not audit['budget_reset'] and not audit['end_to_end_speedup_claim']
        training = attach_panel(bridge, audit, budget)
        assert training['id'] != bridge['id']
        assert training['component'] == bridge['teacher_row']['component']
        raw, _ = enumerate_panel(training, budget)
        assert len(raw) == audit['live_source_panel_size']
        assert {from_raw_action(a, budget, audit['native_conditions']).id for a in raw} == {e['action_id'] for e in audit['pending']}
        with pytest.raises(ValueError): enumerate_panel(training, replace(budget, max_candidates=1))
        broken = {**training['candidate_context'], 'source': '0'*64}
        with pytest.raises(VerificationError): enumerate_panel({**training, 'candidate_context': broken}, budget)
        # A valid live action omitted from the pending panel must not be injected.
        no_expert = dict(training['candidate_context']); no_expert.pop('id')
        no_expert['actions'] = [a for a in no_expert['actions'] if a['id'] != audit['native_expert_id']]
        no_expert['id'] = digest_json(no_expert)
        with pytest.raises(VerificationError): enumerate_panel({**training, 'candidate_context': no_expert}, budget)
        from wolfsymb_neural.learning.controller_data import matched
        _, metadata, graph = matched(training, budget=replace(budget, seconds=2, max_actions=1,
                                    max_depth=1, max_states=2), panel_size=2, maximum=4)
        allowed = {from_raw_action(a, budget, training['conditions']).id for a in raw}
        assert metadata['actions'] and all(a['id'] in allowed for a in metadata['actions'])
        assert metadata['candidate_context']['id'] == training['candidate_context']['id']
        assert graph['family']['provenance']['budget']['max_depth'] == 1
        events = document['stats']['decision_trace']['events']
        enumeration = next(e for e in events if e['kind'] == 'enumerate' and e['source'] == bridge['decision_source'])
        saved = enumeration['candidate_context']['identity_root']
        enumeration['candidate_context']['identity_root'] = '0' * 64
        with pytest.raises(VerificationError): audit_bridge(bridge, document)
        enumeration['candidate_context']['identity_root'] = saved
    with pytest.raises(ValueError): audit_bridge({**bridge, 'teacher_row': {**bridge['teacher_row'], 'split': 'validation'}}, document)
    # Additional ancestral guards legitimately change a training action's ID.
    # Native availability must use the original observed domain, retaining both.
    teacher = bridge['teacher_row']
    conditions = (*teacher['conditions'], *kernel.conditions(kernel.parse('1/(z+17)'), budget))
    first = teacher['teacher_continuation'][0]
    decision = kernel.decode(teacher['expression_cbor'])
    rebound = replace(Action.from_dict(first['action']), domain_digest=domain_digest(decision, conditions, budget))
    row = {**teacher, 'conditions': conditions, 'teacher_continuation': [
        {**first, 'action': rebound.to_dict()}, *teacher['teacher_continuation'][1:]]}
    audit = audit_bridge({**bridge, 'teacher_row': row}, document)
    assert audit['covered'] and audit['guard_rebound']
    assert audit['native_expert_id'] != audit['training_expert_id']
    attached = attach_panel({**bridge, 'teacher_row': row}, audit, budget)
    raw, _ = enumerate_panel(attached, budget)
    assert any(from_raw_action(a, budget, conditions) == rebound for a in raw)
