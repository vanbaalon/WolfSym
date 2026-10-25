"""Reconstruct bounded B2 candidate observations without injecting teacher moves.

This is an offline diagnostic, not a search continuation API. A legacy trace can
recover recent targets from a checked creation path, but cannot retroactively
become a full resumable search snapshot.
"""
from dataclasses import asdict, replace
import json

from .. import kernel
from ..actions import domain_digest, execute
from ..check import verify
from ..contracts import Action, Budget
from ..errors import ResourceLimit, VerificationError
from ..search.native import from_raw_action, native_limits
from ..serialization import digest_json
from .failure_coverage import require_train

VERSION = 'checked-frontier-context/1'


def frontier_at(events, cut, *, max_pending=16384, max_bytes=16 << 20):
    """Pending actions immediately BEFORE a recorded select/expand decision.

    Proposal admission/discard/eviction and selection are observed transitions.
    No result after the cut contributes to availability. Repricing, retries and
    staged enumerations require a different transition model and fail clearly.
    """
    if (type(cut) is not int or cut < 0 or type(max_pending) is not int
            or not 1 <= max_pending <= 16384 or type(max_bytes) is not int
            or not 1 <= max_bytes <= 16 << 20):
        raise ValueError('frontier observation bounds')
    if cut >= len(events) or events[cut]['kind'] not in ('select', 'expand'):
        raise ValueError('frontier cut must be a recorded decision boundary')
    live = {}; contexts = {}; last_tick = 0.; attempts = 0; expanded = 0
    for i, event in enumerate(events[:cut + 1]):
        if event['sequence'] != i:
            raise VerificationError('incomplete frontier trace prefix')
        tick = event['elapsed_seconds']
        if not isinstance(tick, (int, float)) or not last_tick <= tick < float('inf'):
            raise VerificationError('invalid frontier clock')
        last_tick = tick
        if i == cut:
            break  # The selected action is available at the decision boundary.
        kind = event['kind']; key = (event['source'], event['action_id'])
        if (kind in ('handoff', 'guidance', 'proposal_resume', 'retry_defer')
                or event['outcome'] in ('retry', 'retry_started')):
            raise ValueError('frontier observation requires unchanged legacy-proposal B2')
        if kind == 'enumerate':
            if event['source'] in contexts:
                raise ValueError('repeated source enumeration requires ticketed context')
            context = event.get('candidate_context')
            if context is not None and (context.get('schema') != 'native-candidate-context/1'
                    or context['stage'] != 'all' or context['root_only']
                    or context['profile'] != 'audit-lazy' or context['catalogue'] != 'v3'):
                raise ValueError('unsupported candidate context')
            contexts[event['source']] = event
            expanded += 1
        elif kind == 'proposal':
            if event['source'] not in contexts or key in live:
                raise VerificationError('proposal has absent or ambiguous enumeration context')
            live[key] = event
        elif kind in ('select', 'evict', 'discard', 'cached_skip'):
            if kind in ('select', 'evict', 'discard') and key not in live:
                raise VerificationError('unobserved frontier removal')
            live.pop(key, None)
        elif kind == 'attempt':
            attempts += 1
        # Native logs a proposal before rejecting it or evicting the old worst.
        # One transient extra entry is valid, but no decision can retain it.
        if len(live) > max_pending + 1:
            raise ResourceLimit('frontier candidate bound')
    if len(live) > max_pending:
        raise ResourceLimit('frontier candidate bound')
    # All serialized fields are structural strings/scalars, never expression pointers.
    result = {'schema': VERSION, 'cut_sequence': cut, 'cut_seconds': last_tick,
              'attempts_consumed': attempts, 'sources_expanded': expanded,
              'contexts': contexts,
              'pending': sorted(live.values(), key=lambda e: (e['priority'], e['action_id'], e['source'])),
              'scope': 'observed pending B2 actions; not a resumable solver state'}
    raw = json.dumps(result, allow_nan=False, separators=(',', ':')).encode()
    if len(raw) > max_bytes:
        raise ResourceLimit('frontier serialized byte bound')
    result['serialized_bytes'] = len(raw)
    return result


def audit_bridge(bridge, document):
    """Compare fresh legacy, fresh audited, and actual recent-target catalogues."""
    row = bridge['teacher_row']; require_train(row)
    if document['strategy'] != 'b2':
        raise ValueError('context audit requires B2')
    budget = Budget(**document['budget'])
    if budget.catalogue != 'v3':
        raise ValueError('context audit requires v3')
    audit_budget = replace(budget, seconds=30)
    source = kernel.decode(document['source_cbor']); origin = kernel.digest(source)
    if origin != document['source_digest']:
        raise VerificationError('context root identity differs')
    events = document['stats']['decision_trace']['events']
    cut = bridge['episode']['cut_sequence']
    frontier = frontier_at(events, cut)
    source_id = bridge['decision_source']
    observed = [e for e in events[:cut] if e['kind'] == 'proposal' and e['source'] == source_id]
    if not observed or source_id not in frontier['contexts']:
        raise VerificationError('bridge source has no observed candidate panel')
    conditions = kernel.conditions(source, audit_budget)
    segments = row['provenance']['student_segments']
    if len(segments) != 1 or segments[0]['source_digest'] != origin:
        raise ValueError('context audit requires the original checked creation path')
    parent = None; checks = []
    for step in segments[0]['trace']:
        action = Action.from_dict(step['action'])
        if action.source != kernel.digest(source):
            raise VerificationError('stale context creation action')
        # Every prefix state must already exist at the observation boundary.
        matches = [e for e in events[:cut] if e['kind'] == 'result'
                   and e['outcome'] == 'checked_child' and e['child'] == step['after']
                   and e['source'] == action.source and e['action_id'] == action.id]
        if not matches:
            raise VerificationError('context creation path uses a future or unobserved edge')
        child = execute(source, action, budget=audit_budget, conditions=conditions)
        if kernel.digest(child) != step['after']:
            raise VerificationError('context creation replay differs')
        check = verify(source, child, budget=audit_budget)
        if not check.accepted:
            raise VerificationError('context creation check disagrees')
        checks.append(asdict(check)); parent, source = source, child
    if source_id != kernel.digest(source) or source_id != kernel.digest(kernel.decode(row['expression_cbor'])):
        raise VerificationError('context decision source differs')
    nodes = kernel.validate(source, audit_budget)
    old = set(kernel.validate(parent, audit_budget)) if parent is not None else set(nodes)
    recent = [node for node in nodes if node not in old]
    enumeration = frontier['contexts'][source_id]
    if enumeration['depth'] != len(segments[0]['trace']):
        raise VerificationError('context root depth differs')
    captured = enumeration.get('candidate_context')
    if captured is not None:
        if (captured['identity_root'] != origin
                or captured['parent'] != (kernel.digest(parent) if parent is not None else '')
                or set(captured['recent']) != {kernel.digest(n) for n in recent}
                or len(captured['recent']) != len(recent)
                or captured['max_candidates'] != budget.max_candidates
                or captured['max_subsets'] != budget.max_subsets):
            raise VerificationError('captured creation context differs')
    expert = Action.from_dict(row['teacher_continuation'][0]['action'])
    if expert.domain_digest != domain_digest(source, row['conditions'], audit_budget):
        raise VerificationError('teacher context guard identity differs')
    # Garden teachers retain additional ancestral guards. Native observation IDs
    # bind the original search root plus this source instead. Preserve both;
    # compare the same typed move under the native observation's domain.
    native_expert = replace(expert, domain_digest=domain_digest(source, conditions, audit_budget))
    limits = native_limits(audit_budget)

    def panel(profile, changed):
        session = kernel.ws._core.neural.Session()
        if profile != 'legacy':
            session.search_profile(profile, 512)
        raw, complete = session.enumerate(source, limits, recent=changed)
        return [from_raw_action(a, audit_budget, conditions) for a in raw], complete

    legacy, _ = panel('legacy', [])
    fresh, _ = panel('audit-lazy', [])
    actual, complete = panel('audit-lazy', recent)
    by_id = {a.id: a for a in actual}
    observed_ids = [e['action_id'] for e in observed]
    if len(set(observed_ids)) != len(observed_ids):
        raise VerificationError('ambiguous historical source panel')
    missing = [ident for ident in observed_ids if ident not in by_id]
    observed_set = set(observed_ids)
    order_matches = [a.id for a in actual if a.id in observed_set] == observed_ids
    for event in observed:
        if 'target' in event and event['action_id'] in by_id:
            a = by_id[event['action_id']]
            if (a.target != event['target'] or a.operation != event['operation']
                    or list(a.arguments.subset) != event['subset']
                    or a.arguments.variable != event['variable']
                    or a.arguments.inner_op != event['inner_op'] or a.arguments.coeff_op != event['coeff_op']):
                raise VerificationError('captured typed proposal differs')
    if captured is not None and (complete != captured['complete'] or len(actual) != enumeration['cost']):
        raise VerificationError('captured bounded catalogue differs')
    pending = [e for e in frontier['pending'] if e['source'] == source_id]
    # Domain rebinding is checked, not silently ignored when matching experts.
    expert_live = any(e['action_id'] == native_expert.id for e in pending)
    remaining_actions = max(0, budget.max_actions - frontier['attempts_consumed'])
    return {'schema': VERSION, 'bridge': bridge['id'], 'component': row['component'],
            'decision_source': source_id, 'depth': enumeration['depth'],
            'recent_nodes': len(recent), 'context_origin': 'captured' if captured else 'checked-prefix-derived',
            'legacy_expert_available': native_expert in legacy, 'audited_fresh_expert_available': native_expert in fresh,
            'contextual_expert_available': native_expert in actual, 'expert_pending_at_cut': expert_live,
            'native_expert_id': native_expert.id, 'training_expert_id': expert.id,
            'guard_rebound': native_expert.id != expert.id,
            'observed_panel_size': len(observed), 'live_source_panel_size': len(pending),
            'contextual_catalogue_size': len(actual), 'catalogue_complete': complete,
            'missing_observed_actions': missing, 'observed_order_matches': order_matches,
            'covered': not missing and order_matches and native_expert in actual and expert_live,
            'prefix_steps_replayed': len(checks), 'prefix_checks': checks,
            'remaining_actions': remaining_actions, 'remaining_depth': budget.max_depth-enumeration['depth'],
            'pending': pending, 'context': captured or {'schema': 'checked-prefix-derived/1',
                'recent': [kernel.digest(n) for n in recent],
                'parent': kernel.digest(parent) if parent is not None else '', 'identity_root': origin, 'stage': 'all'},
            'live_actions': [by_id[e['action_id']].to_dict() for e in pending if e['action_id'] in by_id],
            'native_conditions': conditions,
            'unknown_alternatives_masked': True, 'budget_reset': False,
            'end_to_end_speedup_claim': False, 'frontier_serialized_bytes': frontier['serialized_bytes']}


def attach_panel(bridge, audit, budget):
    """Annotate an existing checked teacher row; this generates no new labels."""
    if not audit['covered'] or audit['bridge'] != bridge['id']:
        raise VerificationError('only a covered bridge can supply a training panel')
    row = bridge['teacher_row']; require_train(row)
    body = {'schema': VERSION+'/panel', 'source': audit['decision_source'],
            'profile': 'audit-lazy', 'stage': 'all', 'catalogue': budget.catalogue,
            'recent': audit['context']['recent'], 'native_conditions': audit['native_conditions'],
            'actions': audit['live_actions'], 'catalogue_complete': audit['catalogue_complete'],
            'remaining_actions': audit['remaining_actions'], 'remaining_depth': audit['remaining_depth'],
            'proposal_limits': {k: getattr(budget, k) for k in (
                'max_candidates', 'max_subsets', 'max_nodes', 'max_terms', 'max_power', 'max_coefficient_bits')},
            'observation_cut': bridge['episode']['cut_sequence'],
            'scope': 'conditional source panel from recorded B2 frontier; not an online resume'}
    body['id'] = digest_json(body)
    if len(json.dumps(body).encode()) > 16 << 20:
        raise ResourceLimit('training panel serialized byte bound')
    return {**row, 'id': digest_json([VERSION, row['id'], body['id']]), 'candidate_context': body,
            'provenance': {**row['provenance'], 'candidate_context_parent': row['id'],
                           'new_independent_ancestry': False}}


def enumerate_panel(row, budget, *, expr=None, conditions=None):
    """Use only observed pending choices, validating every move against native.

    Historical rows without a context retain the original enumeration behavior.
    No teacher move is appended when it is absent from the captured panel.
    """
    if row.get('path_context') is not None:
        from .path_context import enumerate_panel as path_panel
        return path_panel(row,budget,expr=expr,conditions=conditions)
    source = kernel.decode(row['expression_cbor']) if expr is None else expr
    session = kernel.ws._core.neural.Session()
    context = row.get('candidate_context')
    if context is None:
        profile = row.get('proposal_profile', 'legacy')
        if profile not in ('legacy', 'audit-lazy'):
            raise ValueError('unknown teacher proposal profile')
        if profile != 'legacy': session.search_profile(profile, 512)
        return session.enumerate(source, native_limits(budget))
    require_train(row)
    body = dict(context); ident = body.pop('id')
    if (digest_json(body) != ident or body['schema'] != VERSION+'/panel'
            or body['source'] != kernel.digest(source) or body['catalogue'] != budget.catalogue
            or body['profile'] != 'audit-lazy' or body['stage'] != 'all'):
        raise VerificationError('training panel identity/context differs')
    if len(json.dumps(context).encode()) > 16 << 20 or len(body['actions']) > 16384:
        raise ResourceLimit('training panel bound')
    if (set(body['proposal_limits']) != {'max_candidates', 'max_subsets', 'max_nodes', 'max_terms', 'max_power', 'max_coefficient_bits'}
            or type(body['remaining_actions']) is not int or body['remaining_actions'] < 1
            or type(body['remaining_depth']) is not int or body['remaining_depth'] < 1):
        raise VerificationError('invalid training context limits')
    if any(getattr(budget, k) != value for k, value in body['proposal_limits'].items()):
        raise ValueError('teacher proposal limits differ from the observed panel')
    nodes = {kernel.digest(n): n for n in kernel.validate(source, budget)}
    if len(set(body['recent'])) != len(body['recent']) or any(k not in nodes for k in body['recent']):
        raise VerificationError('training panel has stale recent targets')
    session.search_profile('audit-lazy', 512)
    raw, complete = session.enumerate(source, native_limits(budget), recent=[nodes[k] for k in body['recent']])
    native = {from_raw_action(a, budget, body['native_conditions']).id: a for a in raw}
    if complete != body['catalogue_complete']:
        raise VerificationError('training catalogue truncation differs')
    chosen = []; seen = set()
    for record in body['actions']:
        action = Action.from_dict(record)
        if action.id in seen or action.id not in native:
            raise VerificationError('pending action absent or duplicated in live catalogue')
        seen.add(action.id); chosen.append(native[action.id])
    if not chosen:
        raise VerificationError('empty pending training panel')
    # Membership is checked under both identities: original search guards and
    # the stronger ancestral guards retained by the teacher.
    guards = row.get('conditions', ()) if conditions is None else conditions
    expert = Action.from_dict(row['teacher_continuation'][0]['action'])
    if not any(from_raw_action(a, budget, guards) == expert for a in chosen):
        raise VerificationError('teacher action is not in the observed pending panel')
    return chosen, complete and len(chosen) == len(raw)
