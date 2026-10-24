"""Bounded, resumable staging for the search-seed collection; never a training loader.

screen:   build every family candidate in isolated workers (one FLINT thread) and
          record size, encoder shape, supported domain and overlap keys.
plan:     drop exact duplicates, encoder-ineligible, unsupported and frozen
          validation/test collisions, then allocate 150/200/150 seeds to the three
          leaf strata with a balanced deterministic max-flow (at most 15 per family).
build:    regenerate each planned seed from its recorded parameters and check CBOR
          round trip, structural identity, supported domain, size and definedness.
diagnose: a small stratified sample through bounded native B2; every trace is
          replayed by the Python executor and checked; best found, not optimal.
export:   compressed JSONL plus a checksummed manifest; every row stays
          split="unassigned", training_admitted=false.
report:   counts by family, ancestry, stratum, encoder eligibility and diagnostic
          category, plus exclusions, unresolved checks and representative seeds.
"""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import gzip
import hashlib
import json
import platform
from pathlib import Path
import random
import sqlite3
import subprocess
import sys
import time

from .. import kernel
from ..check import evaluate_fraction, verify
from ..contracts import Budget, Goal
from ..errors import ResourceLimit, VerificationError
from ..measures import leaf_count
from ..serialization import canonical_json, digest_json
from . import search_seed_families as F
from .authored_extra import LIMITS, _append, _atomic, _pool_loop, _validate_job, independent_check
from .authored_multistep_audit import _authored_keys
from .benchmark_corpus_v2 import _exclusive
from .benchmark_v1 import renaming_fingerprint

VERSION = 'search-seed-staging/1'
RECORD_SCHEMA = 'search-seed/1'
ROOT = Path(__file__).parents[1]
SOURCES = ('data/search_seeds.py', 'data/search_seed_families.py', 'data/search_seeds_worker.py', 'data/authored_extra.py',
           'data/authored_extra_families.py', 'data/authored_multistep_audit.py', 'data/multistep_strategy.py',
           'data/benchmark_v1.py', 'data/benchmark_corpus_v2.py', 'kernel.py', 'check.py', 'contracts.py', 'measures.py',
           'serialization.py', 'errors.py', 'search/native.py')
STRATA = ('100_299', '300_999', '1000_10000')
QUOTAS = {'100_299': 150, '300_999': 200, '1000_10000': 150}
PER_FAMILY = 15
ENCODER = {'max_nodes': 512, 'max_symbols': 8, 'preferred_symbols': 4}
SCREEN_SECONDS, RECORD_SECONDS, DIAGNOSTIC_SECONDS = 60., 120., 300.
DIAGNOSTIC_PER_STRATUM = 20
DIAGNOSTIC_BUDGET = dict(catalogue='v2', max_states=200, max_actions=20000, max_depth=8, max_candidates=512, max_subsets=32,
                         max_nodes=400_000, max_terms=400_000, max_coefficient_bits=1 << 17, max_power=256, growth_factor=8.)
SUPPORTED_KINDS = {'add', 'mul', 'pow', 'symbol', 'number'}
# Shared helper code that links families beyond their declared ancestry component. Generic operations
# (Leibniz determinant, differentiation, substitution) are not counted as ancestry.
SHARED_MECHANISMS = {
    'cramer_solve': ('pade_reconstruction', 'markov_stationary', 'hitting_probability', 'radical_chain_steady_state', 'mixed_equilibrium',
                     'quadratic_programme', 'bridge_impedance', 'least_squares_fit'),
    'graph_catalogue': ('matching_polynomial', 'fortuin_kasteleyn_sum', 'effective_resistance', 'secular_determinant'),
    'euclid_remainders': ('remainder_sequence', 'sturm_chain'),
    'half_angle_points': ('inscribed_polygon_area', 'six_points_on_conic', 'parametrisation_residual', 'evolute'),
}


def stratum(leaves):
    if leaves < 100: return 'under_100'
    if leaves < 300: return STRATA[0]
    if leaves < 1000: return STRATA[1]
    if leaves <= 10000: return STRATA[2]
    return 'over_10000'


def seed_id(family, key): return f'{family}--{digest_json({"family": family, "key": key})[:12]}'


def identity():
    return {'schema': VERSION, 'record_schema': RECORD_SCHEMA, 'families_version': F.VERSION, 'kernel': kernel.provenance(),
            'python': platform.python_version(), 'flint_threads_per_worker': 1,
            'sources': {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in SOURCES}}


def _pin(directory):
    path = directory/'identity.json'; current = json.loads(json.dumps(identity()))
    if path.exists() and json.loads(path.read_text()) != current:
        raise ValueError('search-seed source/kernel/Python changed; choose a fresh directory')
    _atomic(path, current)
    return current


def resume_identity(directory): return digest_json(json.loads((Path(directory)/'identity.json').read_text()))


# ------------------------------------------------------------------ domain

def supported(expr):
    """Scalar rational functions over Q with integer powers only."""
    if expr.context.characteristic != 0: return 'characteristic_not_zero'
    for node in kernel.validate(expr, LIMITS):
        if node.kind not in SUPPORTED_KINDS: return f'unsupported_node_{node.kind}'
        if node.kind == 'pow':
            exponent = node.args[1]
            if exponent.kind != 'number' or kernel.rational_value(exponent).denominator != 1: return 'non_integer_power'
        if node.kind == 'symbol' and node.assumptions: return 'assumed_symbol'
    return None


def _construction_divisors(dom):
    return [{'kind': 'nonzero', 'expression': kernel.text(g), 'expression_cbor': kernel.encode(g), 'digest': key}
            for key, g in sorted(dom.guards.items())]


def defined_sample(expr, guards, deadline, points=8):
    """The seed evaluates at points where every construction divisor is nonzero."""
    variables = sorted({s for e in (expr, *guards) for s in kernel.symbols(e)}, key=lambda s: s.name)
    nodes = {e: kernel.validate(e, LIMITS, deadline) for e in (expr, *guards)}
    rng = random.Random(int(kernel.digest(expr), 16)); good = 0; undefined = 0
    for attempt in range(256):
        deadline()
        point = {s: Fraction(rng.randint(-97, 97), rng.randint(1, 7)) for s in variables}
        try:
            if any(evaluate_fraction(g, point, budget=LIMITS, nodes=nodes[g], deadline=deadline) == 0 for g in guards): continue
        except ZeroDivisionError: continue
        try: evaluate_fraction(expr, point, budget=LIMITS, nodes=nodes[expr], deadline=deadline)
        except ZeroDivisionError: undefined += 1; continue   # a kernel-retained denominator vanished off the construction guards
        good += 1
        if good == points: return {'status': 'passed', 'points': points, 'attempts': attempt+1, 'undefined_points': undefined}
    return {'status': 'unresolved', 'points': good, 'attempts': 256, 'undefined_points': undefined}


def keys_for(expr, seconds):
    keys = {'canonical_key': None, 'canonical_status': 'not_computed', 'renaming_key': None, 'renaming_status': 'not_computed'}
    try:
        with kernel.ws.time_limit(seconds):
            canonical = kernel.canonical_rational(expr)
            keys['canonical_key'] = kernel.digest(canonical); keys['canonical_status'] = 'computed'
            keys['value_class'] = ('nonconstant' if kernel.symbols(canonical) else 'constant_zero' if canonical == 0 else 'constant_nonzero')
    except Exception as error:
        keys['canonical_status'] = f'unresolved_{type(error).__name__}'; return keys
    try:
        keys['renaming_key'] = renaming_fingerprint(expr, seconds=seconds); keys['renaming_status'] = 'computed'
    except ValueError as error:
        keys['renaming_status'] = 'unsupported_more_than_four_symbols' if 'four' in str(error) else f'unsupported: {error}'[:120]
    except Exception as error:
        keys['renaming_status'] = f'unresolved_{type(error).__name__}'
    return keys


# ------------------------------------------------------------------ workers

def screen_case(family, key, seconds=SCREEN_SECONDS):
    kernel.ws.set_threads(1); started = time.monotonic()
    with kernel.ws.time_limit(seconds):
        item = F.candidate(family, key); built = item['build']()
        if built is None: return {'family': family, 'key': key, 'seed_id': seed_id(family, key), 'error': 'construction_rejected'}
        expr, dom = built
        row = {'family': family, 'key': key, 'seed_id': seed_id(family, key), 'params': item['params'], 'rng_seed': item['rng_seed'],
               'digest': kernel.digest(expr), 'leaves': leaf_count(expr, LIMITS), 'dag_nodes': len(kernel.validate(expr, LIMITS)),
               'symbols': sorted(s.name for s in kernel.symbols(expr)), 'unsupported': supported(expr), 'divisors': len(dom.guards)}
    row['stratum'] = stratum(row['leaves'])
    row['encoder_eligible'] = row['dag_nodes'] <= ENCODER['max_nodes'] and len(row['symbols']) <= ENCODER['max_symbols']
    if row['stratum'] in STRATA and row['encoder_eligible'] and not row['unsupported']:
        row['keys'] = keys_for(expr, max(5., min(30., seconds-(time.monotonic()-started))))
        if 'DivisionByZero' in row['keys']['canonical_status'] or 'ZeroDivision' in row['keys']['canonical_status']:
            row['unsupported'] = 'identically_undefined_denominator'
    row['seconds'] = round(time.monotonic()-started, 3)
    return row


def record_case(slot, seconds=RECORD_SECONDS):
    """Regenerate one planned seed from its parameters and check it; returns the staged record."""
    kernel.ws.set_threads(1); started = time.monotonic()
    def deadline():
        if time.monotonic()-started >= seconds: raise TimeoutError('record deadline')
    family, key = slot['family'], slot['key']
    component, tags, explanation, phenomena, maker, related = F.FAMILIES[family]
    with kernel.ws.time_limit(seconds):
        item = F.candidate(family, key)
        if json.loads(json.dumps(item['params'])) != slot['params'] or item['rng_seed'] != slot['rng_seed']:
            raise ValueError('recorded constructor parameters changed')
        expr, dom = item['build']()
        again, _ = F.candidate(family, key)['build']()
        if kernel.digest(expr) != slot['digest'] or kernel.digest(again) != slot['digest']: raise ValueError('construction is not reproducible')
        encoded = kernel.encode(expr); decoded = kernel.decode(encoded)
        if decoded != expr or kernel.digest(decoded) != slot['digest'] or kernel.encode(decoded) != encoded: raise ValueError('CBOR round trip failed')
        reason = supported(expr)
        if reason: raise ValueError(f'unsupported domain: {reason}')
        leaves, nodes, symbols = leaf_count(expr, LIMITS), len(kernel.validate(expr, LIMITS)), sorted(s.name for s in kernel.symbols(expr))
        if (leaves, nodes, symbols) != (slot['leaves'], slot['dag_nodes'], slot['symbols']): raise ValueError('size differs from the plan')
        conditions = kernel.conditions(expr, LIMITS)
        defined = defined_sample(expr, list(dom.guards.values()), deadline)
        keys = keys_for(expr, max(5., min(30., seconds-(time.monotonic()-started))))
    if keys['canonical_key'] != slot['keys']['canonical_key'] or keys['renaming_key'] != slot['keys']['renaming_key']:
        raise ValueError('overlap keys differ from the plan')
    kept = {c['digest'] for c in conditions}
    row = {'schema': RECORD_SCHEMA, 'purpose': 'search_seed_engineering_only', 'split': 'unassigned', 'training_admitted': False,
           'seed_id': slot['seed_id'], 'family': family, 'category': 'construction',
           'ancestry': {'component': component, 'shared_mechanisms': sorted(m for m, fs in SHARED_MECHANISMS.items() if family in fs),
                        'related_existing_lineages': [list(r) for r in related]},
           'topic_tags': list(tags),
           'constructor': {'module': 'wolfsymb_neural.data.search_seed_families', 'version': F.VERSION, 'function': maker.__name__,
                           'key': key, 'params': slot['params'], 'rng_seed': slot['rng_seed'], 'rng': 'random.Random(rng_seed)'},
           'expression_cbor': encoded, 'digest': slot['digest'],
           'domain': {'field': 'Q', 'powers': 'integer', 'construction_divisors': _construction_divisors(dom),
                      'kernel_conditions': conditions,
                      'construction_divisors_absent_from_kernel_conditions': sorted(set(dom.guards)-kept)},
           'size': {'leaves': leaves, 'dag_nodes': nodes, 'symbols': len(symbols), 'symbol_names': symbols, 'stratum': stratum(leaves)},
           'encoder': {'eligible': nodes <= ENCODER['max_nodes'] and len(symbols) <= ENCODER['max_symbols'], **ENCODER,
                       'within_preferred_symbols': len(symbols) <= ENCODER['preferred_symbols']},
           'value_class': keys.get('value_class', 'unresolved'),
           'explanation': explanation, 'expected_phenomena': list(phenomena),
           'keys': keys,
           'verification': {'regenerated_from_parameters': 'passed', 'cbor_round_trip': 'passed', 'structural_identity': 'passed',
                            'supported_domain': 'passed', 'size': 'passed', 'defined_sample': defined},
           'overlap': slot['overlap'], 'review': {'human_review': 'pending'}}
    row['id'] = digest_json(row)
    return row


def validate_record(row, slot):
    document = dict(row); ident = document.pop('id')
    if digest_json(document) != ident: raise ValueError(f'search-seed record checksum mismatch: {slot["seed_id"]}')
    if row['schema'] != RECORD_SCHEMA or row['seed_id'] != slot['seed_id'] or row['family'] != slot['family'] or row['digest'] != slot['digest']:
        raise ValueError(f'search-seed slot mismatch: {slot["seed_id"]}')
    if row['training_admitted'] is not False or row['split'] != 'unassigned':
        raise ValueError('staged search seeds cannot be promoted by relabeling')
    return row


def _categorise(initial_leaves, steps):
    if not steps: return 'unresolved_no_trace'
    final = steps[-1]['leaves_after']
    if final >= initial_leaves: return 'unresolved_no_improvement'
    if len(steps) == 1: return 'one_step'
    return 'temporary_growth' if any(s['leaves_after'] > s['leaves_before'] for s in steps) else 'observed_multi_step'


def diagnose_case(slot, seconds=DIAGNOSTIC_SECONDS):
    from ..actions import StateCache, enumerate_actions, execute
    from ..search import native
    from .multistep_strategy import BUDGET as STEP_BUDGET
    kernel.ws.set_threads(1); started = time.monotonic()
    def deadline():
        if time.monotonic()-started >= seconds: raise TimeoutError('diagnostic deadline')
    with kernel.ws.time_limit(seconds):
        expr, dom = F.candidate(slot['family'], slot['key'])['build']()
        if kernel.digest(expr) != slot['digest']: raise ValueError('construction is not reproducible')
        conditions = kernel.conditions(expr, STEP_BUDGET)
        memo = StateCache(STEP_BUDGET)
        root_actions, root_complete = enumerate_actions(expr, budget=STEP_BUDGET, memo=memo, conditions=conditions)
        budget = Budget(seconds=max(10., seconds/2), **DIAGNOSTIC_BUDGET)
        result = native.search(expr, goal=Goal(), budget=budget, strategy='b2')
        initial = leaf_count(expr, STEP_BUDGET); state, steps = expr, []
        for step in result.trace:   # replay in the Python executor; each step is checked at its changed subtree
            before = leaf_count(state, STEP_BUDGET)
            state = execute(state, step.action, budget=STEP_BUDGET, memo=memo, conditions=conditions)
            if kernel.digest(state) != step.after: raise ValueError('native step disagrees with the Python executor')
            steps.append({'action': step.action.to_dict(), 'after': step.after, 'operation': step.action.operation,
                          'leaves_before': before, 'leaves_after': leaf_count(state, STEP_BUDGET)})
        checks = {'trace_replay': 'passed' if steps else 'no_trace'}
        if steps:
            check = verify(expr, state, budget=STEP_BUDGET, samples=8, deadline=deadline)
            checks['exact_kernel'] = {'status': check.kernel_verdict, 'trust': check.trust, 'accepted': check.accepted}
            checks['module_sampler'] = {'status': check.independent, 'samples': check.samples}
            if check.kernel_verdict == 'false' or check.independent == 'failed': raise VerificationError(f'endpoint rejected: {check.reason}')
            checks['independent_endpoint'] = independent_check(expr, state, list(dom.guards.values()), deadline)
    stats = result.stats
    return {'schema': 'search-seed-diagnostic/1', 'seed_id': slot['seed_id'], 'family': slot['family'], 'stratum': slot['stratum'],
            'strategy': 'native_b2', 'limits': {**DIAGNOSTIC_BUDGET, 'seconds': budget.seconds, 'case_seconds': seconds},
            'stop_reason': result.stop_reason, 'budget_limit': stats.budget_limit, 'search_complete': result.search_complete,
            'states_expanded': stats.states_expanded, 'actions_attempted': stats.actions_attempted,
            'max_depth_reached': stats.max_depth_reached, 'catalogue_enumeration_complete': stats.enumeration_complete,
            'root_actions': len(root_actions), 'root_catalogue_complete': root_complete,
            'timed_out': stats.budget_limit in {'wall_time', 'seconds'} or result.stop_reason in {'timeout', 'deadline'},
            'initial_leaves': initial, 'best_found_leaves': steps[-1]['leaves_after'] if steps else initial,
            'best_found_digest': kernel.digest(state), 'best_found_cbor': kernel.encode(state) if steps else None,
            'steps': steps, 'uphill_steps': sum(s['leaves_after'] > s['leaves_before'] for s in steps),
            'category': _categorise(initial, steps), 'checks': checks,
            'claim': 'best found under the recorded limits; not a global optimum', 'seconds': round(time.monotonic()-started, 2)}


def _worker(request, timeout, inprocess):
    if inprocess:
        from .search_seeds_worker import handle
        return handle(request)
    try:
        run = subprocess.run([sys.executable, '-m', 'wolfsymb_neural.data.search_seeds_worker'], input=json.dumps(request),
                             capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return {'error': 'worker_timeout'}
    if run.returncode: return {'error': f'worker exited {run.returncode}: {run.stderr[-400:]}'}
    return json.loads(run.stdout)


# ------------------------------------------------------------------ screening

def _all_candidates():
    return [(family, item['key']) for family in F.FAMILIES for item in F.candidates(family)]


def screen(directory, *, workers=8, seconds=3600, inprocess=False):
    _validate_job(workers, seconds); directory = Path(directory)
    with _exclusive(directory):
        _pin(directory)
        tasks = [{'family': f, 'key': k, 'path': directory/'screen'/f'{seed_id(f, k)}.json', 'timeout': SCREEN_SECONDS+30}
                 for f, k in _all_candidates()]
        tasks = [t for t in tasks if not t['path'].exists()]
        def run_one(task):
            return _worker({'mode': 'screen', 'family': task['family'], 'key': task['key'], 'seconds': SCREEN_SECONDS}, task['timeout'], inprocess)
        def on_result(task, result):
            # Failures and timeouts are recorded and excluded from allocation, never retried silently.
            _atomic(task['path'], result.get('row') or {'family': task['family'], 'key': task['key'], 'seed_id': seed_id(task['family'], task['key']),
                                                        'error': result.get('error', 'unknown')})
            _append(directory/'screen_attempts.jsonl', {'seed_id': seed_id(task['family'], task['key']), 'time': time.time(),
                                                        'status': 'screened' if 'row' in result else 'failed', 'error': result.get('error')})
        beat = lambda: _atomic(directory/'checkpoint.json', {'phase': 'screen', 'time': time.time(),
                                                             'screened': len(list((directory/'screen').glob('*.json')))})
        _pool_loop(tasks, run_one, on_result, workers=workers, seconds=seconds, beat=beat)
        remaining = sum(not (directory/'screen'/f'{seed_id(f, k)}.json').exists() for f, k in _all_candidates())
        return {'status': 'screen_incomplete' if remaining else 'screened', 'remaining': remaining}


# ------------------------------------------------------------------ overlap indexes

def _sha(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_indexes(*, authored=(), corpora=(), garden_indexes=()):
    """Key sets only. Frozen corpora are read through corpus.sqlite key columns, never shards or rows."""
    out = []
    for path in map(Path, authored):
        d, c, r = _authored_keys(path)
        out.append({'name': path.name, 'kind': 'authored_collection', 'structural': d, 'canonical': c, 'renaming': r, 'frozen_eval': {}})
    for path in map(Path, corpora):
        with sqlite3.connect(f'file:{path/"corpus.sqlite"}?mode=ro', uri=True) as db:
            rows = db.execute('SELECT digest, fingerprint, split FROM tasks').fetchall()
        manifest = json.loads((path/'manifest.json').read_text())
        templates = manifest['identity']['registry']['templates']
        evaluation = {s for _, _, s in rows if s != 'train'}
        out.append({'name': path.name, 'kind': 'frozen_corpus', 'structural': {d for d, _, _ in rows}, 'canonical': None,
                    'renaming': {f for _, f, _ in rows}, 'frozen_eval': {'structural': {d for d, _, s in rows if s in evaluation},
                                                                         'renaming': {f for _, f, s in rows if s in evaluation}},
                    'sqlite_sha256': _sha(path/'corpus.sqlite'), 'tasks': len(rows), 'splits': dict(Counter(s for _, _, s in rows)),
                    'reserved_templates': sorted({(t['id'], t['relationship_group'], t['split']) for t in templates})})
    for path in map(Path, garden_indexes):
        index = json.loads((path/'index.json').read_text()); nodes = index['nodes']
        out.append({'name': path.name, 'kind': 'garden_index', 'structural': {n['blob'] for n in nodes},
                    'canonical': {n['canonical_digest'] for n in nodes}, 'renaming': {n['family_key'] for n in nodes}, 'frozen_eval': {},
                    'index_sha256': _sha(path/'index.json'), 'complete': index.get('complete')})
    return out


def overlap_for(row, indexes):
    keys = row.get('keys') or {}; result = {}
    for ix in indexes:
        entry = {'structural': row['digest'] in ix['structural']}
        entry['exact_equivalence'] = ('not_available' if ix['canonical'] is None else
                                      'unresolved' if not keys.get('canonical_key') else keys['canonical_key'] in ix['canonical'])
        entry['renaming'] = (('unsupported' if keys.get('renaming_status', '').startswith('unsupported') else 'unresolved')
                             if not keys.get('renaming_key') else keys['renaming_key'] in ix['renaming'])
        if ix['kind'] == 'frozen_corpus':
            entry['frozen_validation_or_test'] = (row['digest'] in ix['frozen_eval']['structural']
                                                  or (keys.get('renaming_key') or '') in ix['frozen_eval']['renaming'])
            entry['solver_called_on_frozen_inputs'] = False
        result[ix['name']] = entry
    return result


def index_summary(indexes):
    keep = ('name', 'kind', 'sqlite_sha256', 'tasks', 'splits', 'index_sha256', 'complete')
    out = []
    for ix in indexes:
        entry = {k: ix[k] for k in keep if k in ix}
        entry['keys'] = {k: (len(ix[k]) if ix[k] is not None else 'not_available') for k in ('structural', 'canonical', 'renaming')}
        if 'reserved_templates' in ix: entry['reserved_templates'] = [list(t) for t in ix['reserved_templates']]
        out.append(entry)
    return out


# ------------------------------------------------------------------ allocation

def _order(row):
    keys = row.get('keys') or {}
    resolved = keys.get('canonical_status') == 'computed' and keys.get('renaming_status') in {'computed', 'unsupported_more_than_four_symbols'}
    return (not resolved, len(row['symbols']) > ENCODER['preferred_symbols'], digest_json({'seed': row['seed_id']}))


def _maxflow(supply, families, quotas, cap):
    """Edmonds-Karp on source -> family (<= cap) -> stratum (<= supply) -> sink (<= quota); deterministic node order.

    Water-filling: family capacities rise one unit per round, so every family with supply is served before
    any family gets a further seed; augmenting paths never reduce source-edge flow, and the total is the max flow.
    """
    nodes = ['S']+[('f', f) for f in families]+[('s', s) for s in STRATA]+['T']
    capacity = defaultdict(int)
    for (f, s), n in supply.items(): capacity[(('f', f), ('s', s))] = n
    for s in STRATA: capacity[(('s', s), 'T')] = quotas[s]
    flow = defaultdict(int)
    residual = lambda u, v: capacity[(u, v)]-flow[(u, v)]+flow[(v, u)]
    for level in range(1, cap+1):
        for f in families: capacity[('S', ('f', f))] = min(level, sum(supply.get((f, s), 0) for s in STRATA))
        _augment(nodes, flow, residual)
    return {(f, s): flow[(('f', f), ('s', s))]-flow[(('s', s), ('f', f))] for f in families for s in STRATA}


def _augment(nodes, flow, residual):
    while True:
        parent = {'S': None}; queue = ['S']
        while queue and 'T' not in parent:
            u = queue.pop(0)
            for v in nodes:
                if v not in parent and residual(u, v) > 0: parent[v] = u; queue.append(v)
        if 'T' not in parent: break
        path = []; v = 'T'
        while parent[v] is not None: path.append((parent[v], v)); v = parent[v]
        amount = min(residual(u, v) for u, v in path)
        for u, v in path:
            back = min(amount, flow[(v, u)]); flow[(v, u)] -= back; flow[(u, v)] += amount-back


def allocate(rows, indexes):
    """Deterministic: exclusions first, then the smallest per-family cap that fills every quota."""
    exclusions = defaultdict(list); usable = []
    for row in sorted(rows, key=lambda r: (r['family'], r['key'])):
        sid = row.get('seed_id') or seed_id(row['family'], row['key'])
        if 'error' in row: exclusions['construction_error_or_timeout'].append({'seed_id': sid, 'error': row['error']}); continue
        if row['unsupported']: exclusions['unsupported_domain'].append({'seed_id': sid, 'reason': row['unsupported']}); continue
        if row['stratum'] not in STRATA: exclusions[f'size_{row["stratum"]}'].append(sid); continue
        if not row['encoder_eligible']:
            exclusions['encoder_ineligible'].append({'seed_id': sid, 'dag_nodes': row['dag_nodes'], 'symbols': len(row['symbols'])}); continue
        usable.append(row)
    seen, unique = {}, []
    for row in usable:
        if row['digest'] in seen: exclusions['exact_duplicate'].append({'seed_id': row['seed_id'], 'same_as': seen[row['digest']]}); continue
        seen[row['digest']] = row['seed_id']; row = dict(row, overlap=overlap_for(row, indexes))
        if any(v.get('frozen_validation_or_test') for v in row['overlap'].values()):
            exclusions['frozen_validation_or_test_collision'].append(row['seed_id']); continue
        if any(v['structural'] is True for v in row['overlap'].values()):
            exclusions['structural_overlap'].append(row['seed_id']); continue
        # Constant-valued identities collide with every other constant by value alone; they are recorded, not excluded.
        if row['keys'].get('value_class') == 'nonconstant' and any(v['renaming'] is True or v['exact_equivalence'] is True for v in row['overlap'].values()):
            exclusions['equivalence_overlap_with_existing_collection'].append(
                {'seed_id': row['seed_id'], 'indexes': sorted(k for k, v in row['overlap'].items() if v['renaming'] is True or v['exact_equivalence'] is True)})
            continue
        unique.append(row)
    by = defaultdict(list)
    for row in unique: by[(row['family'], row['stratum'])].append(row)
    for group in by.values(): group.sort(key=_order)
    supply = {k: len(v) for k, v in by.items()}; families = sorted({f for f, _ in supply})
    target = sum(QUOTAS.values()); counts, cap = None, None
    for cap in range(1, PER_FAMILY+1):
        counts = _maxflow(supply, families, QUOTAS, cap)
        if sum(counts.values()) == target: break
    slots = []
    for (family, s), n in sorted(counts.items()):
        for row in by.get((family, s), [])[:n]:
            slots.append({k: row[k] for k in ('seed_id', 'family', 'key', 'params', 'rng_seed', 'digest', 'leaves', 'dag_nodes',
                                              'symbols', 'stratum', 'keys', 'overlap')})
    filled = Counter(s['stratum'] for s in slots)
    shortages = {s: QUOTAS[s]-filled[s] for s in STRATA if filled[s] < QUOTAS[s]}
    return {'schema': VERSION, 'quotas': QUOTAS, 'per_family_cap': PER_FAMILY, 'balanced_cap_used': cap, 'selected': len(slots),
            'shortages': shortages, 'per_family': dict(sorted(Counter(s['family'] for s in slots).items())),
            'per_stratum': dict(filled), 'candidates': len(rows), 'eligible_distinct': len(unique),
            'supply': {f'{f}|{s}': n for (f, s), n in sorted(supply.items())},
            'exclusions': {k: v for k, v in sorted(exclusions.items())},
            'selection_digest': digest_json(sorted(s['seed_id'] for s in slots)), 'slots': sorted(slots, key=lambda s: s['seed_id'])}


def plan(directory, *, authored=(), corpora=(), garden_indexes=()):
    directory = Path(directory)
    with _exclusive(directory):
        _pin(directory)
        if (directory/'plan.json').exists(): return json.loads((directory/'plan.json').read_text())
        rows = []
        for family, key in _all_candidates():
            path = directory/'screen'/f'{seed_id(family, key)}.json'
            if not path.exists(): return {'status': 'screen_incomplete', 'resume': 'rerun screen in the same directory'}
            rows.append(json.loads(path.read_text()))
        indexes = load_indexes(authored=authored, corpora=corpora, garden_indexes=garden_indexes)
        document = allocate(rows, indexes)
        document['indexes'] = index_summary(indexes)
        document['index_paths'] = {'authored': [str(p) for p in authored], 'corpora': [str(p) for p in corpora], 'garden': [str(p) for p in garden_indexes]}
        _atomic(directory/'plan.json', document)
        return document


def _plan(directory):
    path = Path(directory)/'plan.json'
    if not path.exists(): raise ValueError('run screen and plan first')
    return json.loads(path.read_text())


# ------------------------------------------------------------------ build and diagnose

def build(directory, *, workers=8, seconds=3600, inprocess=False):
    _validate_job(workers, seconds); directory = Path(directory)
    with _exclusive(directory):
        _pin(directory); slots = _plan(directory)['slots']
        path = lambda s: directory/'records'/f'{s["seed_id"]}.json'
        tasks = [{'slot': s, 'timeout': RECORD_SECONDS+30} for s in slots if not path(s).exists()]
        def run_one(task): return _worker({'mode': 'record', 'slot': task['slot'], 'seconds': RECORD_SECONDS}, task['timeout'], inprocess)
        def on_result(task, result):
            if 'row' in result: _atomic(path(task['slot']), result['row'])
            _append(directory/'record_attempts.jsonl', {'seed_id': task['slot']['seed_id'], 'time': time.time(),
                                                        'status': 'recorded' if 'row' in result else 'failed', 'error': result.get('error')})
        beat = lambda: _atomic(directory/'checkpoint.json', {'phase': 'build', 'time': time.time(),
                                                             'recorded': len(list((directory/'records').glob('*.json')))})
        _pool_loop(tasks, run_one, on_result, workers=workers, seconds=seconds, beat=beat)
        missing = [s['seed_id'] for s in slots if not path(s).exists()]
        return {'status': 'build_incomplete' if missing else 'built', 'missing': missing}


def diagnostic_sample(slots):
    """Deterministic stratified sample: per stratum, one seed per family in hash order, round robin."""
    chosen = []
    for s in STRATA:
        by = defaultdict(list)
        for slot in slots:
            if slot['stratum'] == s: by[slot['family']].append(slot)
        queues = [sorted(v, key=lambda x: digest_json({'diagnostic': x['seed_id']})) for _, v in sorted(by.items(), key=lambda kv: digest_json({'f': kv[0], 's': s}))]
        picked = []
        while len(picked) < DIAGNOSTIC_PER_STRATUM and any(queues):
            for q in queues:
                if q and len(picked) < DIAGNOSTIC_PER_STRATUM: picked.append(q.pop(0))
        chosen += picked
    return chosen


def diagnose(directory, *, workers=8, seconds=3600, inprocess=False):
    _validate_job(workers, seconds); directory = Path(directory)
    with _exclusive(directory):
        _pin(directory); sample = diagnostic_sample(_plan(directory)['slots'])
        path = lambda s: directory/'diagnostics'/f'{s["seed_id"]}.json'
        tasks = [{'slot': s, 'timeout': DIAGNOSTIC_SECONDS+60} for s in sample if not path(s).exists()]
        def run_one(task): return _worker({'mode': 'diagnose', 'slot': task['slot'], 'seconds': DIAGNOSTIC_SECONDS}, task['timeout'], inprocess)
        def on_result(task, result):
            # Timeouts and failures stay visible as unresolved diagnostics.
            _atomic(path(task['slot']), result.get('row') or {'schema': 'search-seed-diagnostic/1', 'seed_id': task['slot']['seed_id'],
                                                             'family': task['slot']['family'], 'stratum': task['slot']['stratum'],
                                                             'category': 'unresolved_timeout' if result.get('error') == 'worker_timeout' else 'unresolved_error',
                                                             'error': result.get('error'), 'quarantine': bool(result.get('quarantine'))})
        beat = lambda: _atomic(directory/'checkpoint.json', {'phase': 'diagnose', 'time': time.time(),
                                                             'diagnosed': len(list((directory/'diagnostics').glob('*.json')))})
        _pool_loop(tasks, run_one, on_result, workers=workers, seconds=seconds, beat=beat)
        missing = [s['seed_id'] for s in sample if not path(s).exists()]
        return {'status': 'diagnose_incomplete' if missing else 'diagnosed', 'sample': len(sample), 'missing': missing}


# ------------------------------------------------------------------ export and report

def load_rows(directory):
    directory = Path(directory); slots = _plan(directory)['slots']; rows = []
    for slot in slots:
        path = directory/'records'/f'{slot["seed_id"]}.json'
        if path.exists(): rows.append(validate_record(json.loads(path.read_text()), slot))
    return rows


def _diagnostics(directory):
    return {json.loads(p.read_text())['seed_id']: json.loads(p.read_text()) for p in sorted((Path(directory)/'diagnostics').glob('*.json'))}


def _diagnostic_summary(d):
    if d is None: return {'sampled': False}
    keep = ('category', 'strategy', 'stop_reason', 'budget_limit', 'timed_out', 'initial_leaves', 'best_found_leaves', 'best_found_digest',
            'uphill_steps', 'catalogue_enumeration_complete', 'error')
    return {'sampled': True, 'steps': len(d.get('steps', [])), **{k: d[k] for k in keep if k in d}}


def export(directory):
    directory = Path(directory)
    with _exclusive(directory):
        current = _pin(directory); document = _plan(directory); rows = load_rows(directory)
        if len(rows) != len(document['slots']): raise ValueError(f'{len(document["slots"])-len(rows)} planned seeds lack records; run build')
        diagnostics = _diagnostics(directory)
        if any(d.get('quarantine') for d in diagnostics.values()): raise ValueError('a diagnostic disagreement is quarantined')
        out = directory/'export'; out.mkdir(exist_ok=True)
        target = out/'seeds.jsonl.gz'; temporary = target.with_suffix('.tmp')
        with gzip.GzipFile(temporary, 'wb', mtime=0) as stream:
            for row in sorted(rows, key=lambda r: r['seed_id']):
                final = {k: v for k, v in row.items() if k != 'id'}
                final['record_id'] = row['id']; final['diagnostic'] = _diagnostic_summary(diagnostics.get(row['seed_id']))
                final['id'] = digest_json(final)
                stream.write((canonical_json(final)+'\n').encode())
        temporary.replace(target)
        diag = out/'diagnostics.jsonl.gz'
        with gzip.GzipFile(diag.with_suffix('.tmp'), 'wb', mtime=0) as stream:
            for seed in sorted(diagnostics): stream.write((canonical_json(diagnostics[seed])+'\n').encode())
        diag.with_suffix('.tmp').replace(diag)
        manifest = {'schema': 'search-seed-manifest/1', 'record_schema': RECORD_SCHEMA, 'records': len(rows),
                    'files': {p.name: {'sha256': _sha(p), 'bytes': p.stat().st_size} for p in (target, diag)},
                    'plan_sha256': _sha(directory/'plan.json'), 'selection_digest': document['selection_digest'],
                    'identity': current, 'resume_identity': resume_identity(directory),
                    'release': {'split': 'unassigned', 'training_admitted': False, 'human_review': 'pending'}}
        _atomic(out/'manifest.json', manifest)
        return {k: manifest[k] for k in ('records', 'files', 'resume_identity')}


def _components(families):
    parent = {f: f for f in families}
    def find(a):
        while parent[a] != a: parent[a] = parent[parent[a]]; a = parent[a]
        return a
    def union(a, b): parent[find(a)] = find(b)
    return parent, find, union


def report(directory, *, representatives=20):
    directory = Path(directory); document = _plan(directory); rows = load_rows(directory); diagnostics = _diagnostics(directory)
    manifest = json.loads((directory/'export'/'manifest.json').read_text())
    families = sorted({r['family'] for r in rows})
    by_component = defaultdict(set)
    for r in rows: by_component[r['ancestry']['component']].add(r['family'])
    parent, find, union = _components(families)
    for fs in by_component.values():
        fs = sorted(fs); [union(fs[0], f) for f in fs[1:]]
    for fs in SHARED_MECHANISMS.values():
        fs = [f for f in fs if f in parent]; [union(fs[0], f) for f in fs[1:]]
    linked = defaultdict(list)
    for f in families: linked[find(f)].append(f)
    count = Counter(r['family'] for r in rows)
    table = lambda key: dict(sorted(Counter(key(r) for r in rows).items()))
    unresolved = {
        'renaming_key': dict(Counter(r['keys']['renaming_status'] for r in rows if r['keys']['renaming_status'] != 'computed')),
        'canonical_key': dict(Counter(r['keys']['canonical_status'] for r in rows if r['keys']['canonical_status'] != 'computed')),
        'defined_sample': [r['seed_id'] for r in rows if r['verification']['defined_sample']['status'] != 'passed'],
        'diagnostics_unresolved': sorted(s for s, d in diagnostics.items() if d['category'].startswith('unresolved')),
        'frozen_corpora_exact_equivalence': 'not_available: frozen indexes carry structural and renaming keys only; no solver was run on frozen inputs',
    }
    canon = defaultdict(list)
    for r in rows:
        if r['keys']['canonical_key']: canon[r['keys']['canonical_key']].append(r['seed_id'])
    overlap = {}
    for ix in document['indexes']:
        name = ix['name']; entries = [r['overlap'][name] for r in rows]
        overlap[name] = {k: sum(e.get(k) is True for e in entries) for k in ('structural', 'exact_equivalence', 'renaming', 'frozen_validation_or_test')}
        overlap[name]['nonconstant_renaming_or_equivalence'] = sum(r['value_class'] == 'nonconstant' and (r['overlap'][name].get('renaming') is True
                                                                   or r['overlap'][name].get('exact_equivalence') is True) for r in rows)
        overlap[name]['not_checkable'] = dict(Counter(f'{k}:{e[k]}' for e in entries for k in ('exact_equivalence', 'renaming') if isinstance(e.get(k), str)))
    reps, seen_f = [], set()
    for r in sorted(rows, key=lambda r: digest_json({'rep': r['seed_id']})):
        if r['family'] in seen_f or len(reps) >= representatives: continue
        if sum(x['stratum'] == r['size']['stratum'] for x in reps) >= -(-representatives//3): continue
        seen_f.add(r['family']); expr = kernel.decode(r['expression_cbor']); text = kernel.text(expr)
        reps.append({'seed_id': r['seed_id'], 'family': r['family'], 'stratum': r['size']['stratum'], 'leaves': r['size']['leaves'],
                     'dag_nodes': r['size']['dag_nodes'], 'symbols': r['size']['symbol_names'], 'params': r['constructor']['params'],
                     'expression': text if len(text) <= 1500 else text[:1500]+' ...[truncated in report only; full CBOR in export]',
                     'diagnostic': _diagnostic_summary(diagnostics.get(r['seed_id']))})
    ex = document['exclusions']
    return {'schema': 'search-seed-report/1', 'collection': directory.name, 'records': len(rows), 'families': len(families),
            'shortages': document['shortages'] or 'none', 'balanced_per_family_cap_used': document['balanced_cap_used'],
            'per_family': dict(sorted(count.items())),
            'per_family_by_stratum': {f: dict(Counter(r['size']['stratum'] for r in rows if r['family'] == f)) for f in families},
            'ancestry_components': {c: {'families': sorted(fs), 'seeds': sum(count[f] for f in fs)} for c, fs in sorted(by_component.items())},
            'ancestry_component_sizes': sorted((sum(count[f] for f in fs) for fs in by_component.values()), reverse=True),
            'mechanism_linked_groups': {'note': 'declared components joined through shared helper code (SHARED_MECHANISMS); generic operations not counted',
                                        'groups': sorted(({'families': sorted(fs), 'seeds': sum(count[f] for f in fs)} for fs in linked.values()),
                                                         key=lambda g: -g['seeds'])},
            'per_stratum': table(lambda r: r['size']['stratum']),
            'value_class': table(lambda r: r['value_class']),
            'value_class_by_family': {f: dict(Counter(r['value_class'] for r in rows if r['family'] == f)) for f in families
                                      if any(r['family'] == f and r['value_class'] != 'nonconstant' for r in rows)},
            'encoder': {'eligible': sum(r['encoder']['eligible'] for r in rows), 'within_preferred_four_symbols': sum(r['encoder']['within_preferred_symbols'] for r in rows),
                        'symbols_histogram': table(lambda r: r['size']['symbols']),
                        'dag_nodes': {'min': min(r['size']['dag_nodes'] for r in rows), 'max': max(r['size']['dag_nodes'] for r in rows)},
                        'leaves': {'min': min(r['size']['leaves'] for r in rows), 'max': max(r['size']['leaves'] for r in rows)}},
            'domain': {'seeds_with_construction_divisors': sum(bool(r['domain']['construction_divisors']) for r in rows),
                       'seeds_with_divisors_erased_by_normalization': sum(bool(r['domain']['construction_divisors_absent_from_kernel_conditions']) for r in rows)},
            'diagnostic': {'sample': len(diagnostics), 'categories': dict(Counter(d['category'] for d in diagnostics.values())),
                           'by_stratum': {s: dict(Counter(d['category'] for d in diagnostics.values() if d['stratum'] == s)) for s in STRATA},
                           'limits': DIAGNOSTIC_BUDGET, 'case_seconds': DIAGNOSTIC_SECONDS,
                           'timed_out': sum(bool(d.get('timed_out')) for d in diagnostics.values()),
                           'catalogue_truncated': sum(d.get('catalogue_enumeration_complete') is False for d in diagnostics.values()),
                           'budget_limits': dict(Counter(str(d.get('budget_limit')) for d in diagnostics.values())),
                           'stop_reasons': dict(Counter(str(d.get('stop_reason')) for d in diagnostics.values())),
                           'claim': 'best found under bounded B2; unresolved seeds stay in the collection'},
            'exclusions': {k: len(v) for k, v in ex.items()}, 'exclusion_details': {k: v for k, v in ex.items() if k not in ('size_under_100',)},
            'excluded_constructions': F.EXCLUDED, 'inverse_scramble_controls': 0,
            'within_collection': {'distinct_inputs': len({r['digest'] for r in rows}),
                                  'exact_equivalence_groups': sorted((sorted(v) for v in canon.values() if len(v) > 1), key=len, reverse=True)},
            'overlap': overlap, 'indexes': document['indexes'], 'unresolved_checks': unresolved,
            'representatives': reps, 'manifest': {'files': manifest['files'], 'resume_identity': manifest['resume_identity']},
            'release': {'split': 'unassigned', 'training_admitted': 0, 'human_review': 'pending'}}


def main(argv=None):
    parser = argparse.ArgumentParser(prog='python -m wolfsymb_neural.data.search_seeds')
    parser.add_argument('command', choices=['screen', 'plan', 'build', 'diagnose', 'export', 'report'])
    parser.add_argument('directory', type=Path)
    parser.add_argument('--workers', type=int, default=8); parser.add_argument('--seconds', type=float, default=3600)
    parser.add_argument('--authored', nargs='*', default=[]); parser.add_argument('--corpus', nargs='*', default=[])
    parser.add_argument('--garden-index', nargs='*', default=[]); parser.add_argument('--output', type=Path)
    args = parser.parse_args(argv)
    if args.command == 'screen': result = screen(args.directory, workers=args.workers, seconds=args.seconds)
    elif args.command == 'plan':
        result = plan(args.directory, authored=args.authored, corpora=args.corpus, garden_indexes=args.garden_index)
        result = {k: v for k, v in result.items() if k not in ('slots', 'supply', 'exclusions', 'indexes')}
    elif args.command == 'build': result = build(args.directory, workers=args.workers, seconds=args.seconds)
    elif args.command == 'diagnose': result = diagnose(args.directory, workers=args.workers, seconds=args.seconds)
    elif args.command == 'export': result = export(args.directory)
    else:
        document = report(args.directory)
        args.output.write_text(json.dumps(document, indent=1, sort_keys=True)+'\n')
        result = {k: document[k] for k in ('records', 'families', 'shortages', 'per_stratum', 'diagnostic')}
    print(json.dumps(result, indent=1, default=str))


if __name__ == '__main__':
    main()
