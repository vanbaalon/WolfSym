"""Executable counterexamples for the parent/module search adapter contract.

These are compatibility observations, not mathematical failures. The probe never
switches either production search or translates one-occurrence edits into macros.
"""
from .. import kernel, Budget
from ..search.native import native_limits


def probe():
    core = kernel.ws._core
    module = getattr(core, 'neural', None)
    if module is None or not all(hasattr(core, name) for name in ('default_actions', 'apply_action', 'simplify', 'subexpr')):
        raise RuntimeError('both native search interfaces are required')
    q = kernel.parse('(x^2-1)/(x-1)')
    e = (q + kernel.parse('z')) * (q + kernel.parse('w'))
    actions = core.default_actions(e, 512)
    action = next(a for a in actions if a['op'] == 'cancel' and core.subexpr(e, a['path']) == q)
    parent = core.apply_action(e, action)
    limits = native_limits(Budget(seconds=1, catalogue='v2'))
    native = module.Session().apply(e, q, 'cancel', limits)
    repeated = {'name': 'all_equal_occurrences', 'contract_matches': parent == native,
        'parent_after': kernel.text(parent), 'module_after': kernel.text(native),
        'parent_leaf_count': kernel.ws.leaf_count(parent), 'module_leaf_count': kernel.ws.leaf_count(native)}
    wrappers = []
    for op in ('num', 'den'):
        try:
            core.apply_action(q, {'op': op, 'path': [], 'inner_op': 'factor'})
        except kernel.operation_error_types():
            wrappers.append(op)
    wrapped = module.Session().apply(q, q, 'num', limits, [], None, 'factor', '')
    poly = kernel.parse('x^2+2*x+1')
    zero_parent = core.simplify(poly, seconds=0., max_states=1, max_candidates=16, patience=1)
    zero_native = module.Session().search(poly, native_limits(Budget(seconds=0, catalogue='v2')))
    empty = core.simplify(poly, propose=lambda _: [], seconds=.5, max_states=1, max_candidates=16, patience=1)
    fields = {'conditions', 'search_complete', 'optimality'} - set(zero_parent)
    checks = [repeated,
        {'name': 'typed_quotient_wrappers', 'contract_matches': not wrappers, 'parent_rejected': wrappers,
            'module_num_factor_result': kernel.text(wrapped)},
        {'name': 'zero_time_means_zero_work', 'contract_matches': zero_parent['states'] == zero_native['stats']['states_expanded'],
            'parent_states': zero_parent['states'], 'module_states': zero_native['stats']['states_expanded']},
        {'name': 'empty_proposer_means_empty_catalogue', 'contract_matches': empty['value'] == poly and not empty['trace'],
            'parent_trace_steps': len(empty['trace']), 'parent_leaf_count': kernel.ws.leaf_count(empty['value'])},
        {'name': 'domain_completeness_and_optimality_metadata', 'contract_matches': not fields, 'missing_parent_fields': sorted(fields)}]
    return {'schema': 'search-integration-contract/1', 'kernel': kernel.provenance(), 'checks': checks,
        'open_contracts': [c['name'] for c in checks if not c['contract_matches']],
        'searches_consolidated': False, 'production_promoted': False,
        'scope': 'behavioral probes only; parent interfaces and mathematical semantics unchanged'}
