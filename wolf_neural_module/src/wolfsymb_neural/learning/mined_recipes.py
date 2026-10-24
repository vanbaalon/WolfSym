"""Train-only short strategy mining and typed local-region portfolio search.

Patterns contain operation descriptors, never executable rules, literal symbols,
subsets or copied expressions. Every instantiation is from the live catalogue.
"""
from dataclasses import replace
import json
from pathlib import Path
import time
import numpy as np

from .. import kernel
from ..contracts import Budget, Check, Goal, SimplifyResult, Statistics, Step, OPERATIONS_V2
from ..errors import ResourceLimit, VerificationError
from ..serialization import digest_json, load_json
from ..search.native import native_limits, from_raw_action
from . import controller as M, controller_data as D
from .arithmetic import Encoder, VERSION as FEATURES
from .checkpoint import atomic, read_tensors, write_tensors, sha
from .multistep import GuardedChecker
from .search_diagnostics import GraphArchive, best_path

VERSION = 'mined-checked-recipes/1'
FIELDS = {'operation', 'inner_op', 'coeff_op', 'scope', 'target_kind'}


def validate_library(library):
    body = dict(library)
    ident = body.pop('id', None)
    if ident != digest_json(body) or body.get('schema') != VERSION or not 1 <= len(body['patterns']) <= 32:
        raise ValueError('invalid mined library identity/size')
    seen = set()
    for pattern in body['patterns']:
        if pattern['id'] != digest_json(pattern['steps']) or pattern['id'] in seen or not 2 <= len(pattern['steps']) <= 4:
            raise ValueError('invalid mined pattern')
        seen.add(pattern['id'])
        for step in pattern['steps']:
            if (set(step) != FIELDS or step['operation'] not in OPERATIONS_V2
                    or step['scope'] not in ('root', 'subtree') or step['target_kind'] not in ('add', 'mul', 'pow')
                    or step['inner_op'] not in ('', 'factor', 'cancel', 'together', 'expand', 'factor_content')
                    or step['coeff_op'] not in ('', 'factor', 'together')):
                raise ValueError('unregistered operation/region pattern')
            op, inner, coeff = step['operation'], step['inner_op'], step['coeff_op']
            if ((op == 'merge_terms' and inner != 'together')
                    or (op in ('num', 'den') and not inner)
                    or (op not in ('merge_terms', 'num', 'den') and inner)
                    or (op != 'collect' and coeff)):
                raise ValueError('invalid typed recipe arguments')
        if any(e['split'] != 'train' for e in pattern.get('examples', ())):
            raise ValueError('validation/test examples cannot enter mined recipes')
    return library


def mine(dataset, *, maximum=24):
    if not 1 <= maximum <= 32:
        raise ValueError('library bound')
    _, manifest = D.load(dataset)
    groups = {}
    source_cases = []
    with GraphArchive(manifest['garden_directory']) as archive:
        for row in sorted(manifest['cases'], key=lambda r: r['id']):
            if row['split'] != 'train' or 'tensors' not in row:
                continue
            graph = archive.graph(row['family'])
            if graph['split'] != 'train':
                raise ValueError('train query points into held family')
            source_cases.append(row['id'])
            path = best_path(row['root'], graph['edges'], graph['costs'], 12)['path']
            forward = {}
            for edge in graph['edges']:
                forward.setdefault(edge['source'], []).append(edge['target'])
            for start in range(len(path)):
                for length in range(2, 5):
                    window = path[start:start + length]
                    if len(window) != length:
                        continue
                    source, endpoint = window[0]['source'], window[-1]['target']
                    immediate = min([graph['costs'][source], *[graph['costs'][n] for n in forward.get(source, ())]])
                    if graph['costs'][endpoint] >= immediate:
                        continue  # No graph-observed advantage over the available single moves.
                    steps = []
                    for edge in window:
                        expr, _, _ = archive.node(edge['source'])
                        target = next(n for n in kernel.postorder(expr, Budget(max_nodes=400000))
                                      if kernel.digest(n) == edge['action'].target)
                        args = edge['action'].arguments
                        steps.append({'operation': edge['action'].operation, 'inner_op': args.inner_op,
                                      'coeff_op': args.coeff_op, 'scope': 'root' if target == expr else 'subtree',
                                      'target_kind': target.kind})
                    ident = digest_json(steps)
                    group = groups.setdefault(ident, {'id': ident, 'steps': steps, 'examples': [], 'components': set()})
                    group['components'].add(row['component'])
                    example = {'case': row['id'], 'family': row['family'], 'split': 'train', 'component': row['component'],
                        'source': source, 'endpoint': endpoint, 'edges': [e['id'] for e in window],
                        'relative_gain': (graph['costs'][source] - graph['costs'][endpoint]) / graph['costs'][source],
                        'uphill': any(graph['costs'][e['target']] > graph['costs'][e['source']] for e in window)}
                    if len(group['examples']) < 8:
                        group['examples'].append(example)
    selected = sorted(groups.values(), key=lambda p: (-len(p['components']), -max(e['relative_gain'] for e in p['examples']), p['id']))[:maximum]
    if not selected:
        return {'schema': VERSION, 'status': 'no_useful_patterns', 'dataset_id': manifest['id'], 'source_cases': source_cases}
    for group in selected:
        group['components'] = sorted(group['components'])
    library = {'schema': VERSION, 'dataset_id': manifest['id'], 'source_cases': source_cases, 'patterns': selected,
        'source_sha256': sha(Path(__file__)), 'selection': 'observed endpoint beats every observed one-edge endpoint; 2-4 primitive steps',
        'human_review_complete': False, 'production_promoted': False, 'frozen_test_opened': False}
    library['id'] = digest_json(library)
    return validate_library(library)


def _matches(raw, spec, expr):
    return (raw['operation'] == spec['operation'] and raw['inner_op'] == spec['inner_op']
        and raw['coeff_op'] == spec['coeff_op'] and raw['target'].kind == spec['target_kind']
        and (raw['target'] == expr) == (spec['scope'] == 'root'))


def search(expr, library, *, budget=None, selector=None, region_policy=None,
           conditions=(), candidates_per_step=2, beam_width=2, names=None):
    validate_library(library)
    budget = budget or Budget(catalogue='v2')
    if budget.catalogue != 'v2' or not 1 <= candidates_per_step <= 8 or not 1 <= beam_width <= 8:
        raise ValueError('bounded typed recipe configuration required')
    started = time.monotonic()
    guards = {c['digest']: c for c in (*conditions, *kernel.conditions(expr, budget))}
    initial = tuple(guards[k] for k in sorted(guards))
    checker = GuardedChecker(expr, [kernel.decode(c['expression_cbor']) for c in initial], budget, point_count=8)
    stats = Statistics()
    session = kernel.ws._core.neural.Session()
    before = kernel.ws.leaf_count(expr)
    best, best_cost, best_trace = expr, before, ()
    patterns = list(library['patterns'])
    if names is not None:
        if len(set(names)) != len(names) or set(names) - {p['id'] for p in patterns}:
            raise ValueError('unknown/duplicate mined recipe')
        patterns = [next(p for p in patterns if p['id'] == name) for name in names]
    attempts, visited = [], {kernel.digest(expr)}
    reason = 'portfolio_complete'
    encoder = Encoder()

    def deadline():
        if time.monotonic() - started >= budget.seconds:
            raise ResourceLimit('wall_time')

    try:
        if selector is not None:
            deadline()
            tick = time.monotonic()
            try:
                order = selector.rank(expr, [p['id'] for p in patterns], max(1e-6, budget.seconds - (tick - started)))
                patterns = [next(p for p in patterns if p['id'] == name) for name in order]
            except (ResourceLimit, ValueError, OverflowError) as error:
                stats.failures.append({'stage': 'portfolio_fallback', 'reason': str(error)})
            finally:
                stats.network_seconds += time.monotonic() - tick
        for pattern in patterns:
            beam = [(expr, (), frozenset((kernel.digest(expr),)))]
            for spec in pattern['steps']:
                next_beam = []
                for state, trace, ancestry in beam:
                    deadline()
                    if len(trace) >= budget.max_depth or stats.states_expanded >= budget.max_states:
                        stats.budget_limit = 'max_depth' if len(trace) >= budget.max_depth else 'max_states'
                        raise ResourceLimit(stats.budget_limit)
                    stats.states_expanded += 1
                    stats.max_depth_expanded = max(stats.max_depth_expanded, len(trace))
                    with kernel.ws.time_limit(max(1e-9, budget.seconds - (time.monotonic() - started))):
                        raw, complete = session.enumerate(state, native_limits(budget))
                    stats.enumeration_complete &= complete
                    candidates = [a for a in raw if _matches(a, spec, state)]
                    actions = [from_raw_action(a, budget, initial) for a in candidates]
                    if region_policy is not None and len(candidates) > 1:
                        tick = time.monotonic()
                        try:
                            out = M.forward(region_policy.parameters, encoder.prepare(state, budget=budget).actions(actions, budget=budget, conditions=initial))
                            remaining = max(1e-6, budget.seconds - (time.monotonic() - started))
                            scores = np.rint((out[:, 0] - .01 * np.exp2(np.clip(out[:, 1], -30, 30)) / remaining) / M.QUANTIZATION)
                            order = sorted(range(len(candidates)), key=lambda i: (-scores[i], actions[i].id))
                            candidates, actions = [candidates[i] for i in order], [actions[i] for i in order]
                        except (ResourceLimit, ValueError, OverflowError) as error:
                            stats.failures.append({'stage': 'region_fallback', 'reason': str(error)})
                        finally:
                            stats.network_seconds += time.monotonic() - tick
                    stats.pruning |= len(candidates) > candidates_per_step
                    for raw_action, action in zip(candidates[:candidates_per_step], actions[:candidates_per_step]):
                        deadline()
                        if stats.actions_attempted >= budget.max_actions:
                            raise ResourceLimit('max_actions')
                        stats.actions_attempted += 1
                        tick = time.monotonic()
                        try:
                            with kernel.ws.time_limit(max(1e-9, budget.seconds - (tick - started))):
                                child = session.apply(state, raw_action['target'], raw_action['operation'], native_limits(budget),
                                    raw_action['subset'], raw_action['variable'], raw_action['inner_op'], raw_action['coeff_op'])
                        except kernel.operation_error_types():
                            stats.operation_failures += 1
                            continue
                        finally:
                            stats.apply_call_seconds += time.monotonic() - tick
                        deadline()
                        cost, identity = kernel.ws.leaf_count(child), kernel.digest(child)
                        stats.max_depth_reached = max(stats.max_depth_reached, len(trace) + 1)
                        if identity in ancestry:
                            stats.duplicate_states += 1
                            continue
                        if cost > before * budget.growth_factor:
                            stats.pruning = True
                            continue
                        tick = time.monotonic()
                        with kernel.ws.time_limit(max(1e-9, budget.seconds - (tick - started))):
                            checker.check(child)
                        stats.checker_seconds += time.monotonic() - tick
                        deadline()
                        steps = (*trace, Step(action, identity))
                        next_beam.append((child, steps, ancestry | {identity}))
                        stats.states_checked += 1
                        visited.add(identity)
                        if cost < best_cost:
                            best, best_cost, best_trace = child, cost, steps
                            stats.improvements.append({'seconds': time.monotonic() - started, 'cost': cost, 'digest': identity})
                next_beam.sort(key=lambda state: (kernel.ws.leaf_count(state[0]), kernel.digest(state[0])))
                stats.pruning |= len(next_beam) > beam_width
                beam = next_beam[:beam_width]
                if not beam:
                    break
            attempts.append({'pattern': pattern['id'], 'frontier': len(beam)})
    except (ResourceLimit, kernel.ws.errors.TimeBudgetExceeded) as error:
        reason = 'budget_exhausted'
        stats.budget_limit = 'wall_time' if isinstance(error, kernel.ws.errors.TimeBudgetExceeded) else str(error)
    stats.elapsed_seconds = time.monotonic() - started
    stats.budget_overrun_seconds = max(0., stats.elapsed_seconds - budget.seconds)
    stats.kernel_seconds = stats.apply_call_seconds
    stats.orchestration_seconds = max(0., stats.elapsed_seconds - stats.kernel_seconds - stats.checker_seconds - stats.network_seconds)
    final_guards = {c['digest']: c for c in (*initial, *kernel.conditions(best, budget))}
    result = SimplifyResult(best, best_trace, before, best_cost,
        Check(True, 'true', 'exact', 'guarded-fraction/1' if best_trace else 'identity', 8 if best_trace else 0),
        tuple(final_guards[k] for k in sorted(final_guards)), stats, reason, Goal(),
        'mined_learned' if selector is not None or region_policy is not None else 'mined_deterministic', False,
        kernel.encode(expr), kernel.digest(expr), budget, True, 'not_claimed', kernel.encode(best))
    document = {'result': result.to_dict(), 'initial_conditions': list(initial), 'library_id': library['id'],
            'recipe_attempts': attempts, 'visited_states': len(visited),
            'model_digest': region_policy.manifest['id'] if region_policy is not None else None}
    document['result']['stats']['elapsed_seconds'] = time.monotonic() - started
    document['result']['stats']['budget_overrun_seconds'] = max(0., document['result']['stats']['elapsed_seconds'] - budget.seconds)
    return document


class Selector:
    def __init__(self, library, weights):
        validate_library(library)
        if weights.shape != (len(library['patterns']), 97, 2) or not np.isfinite(weights).all():
            raise ValueError('invalid mined portfolio weights')
        self.library, self.weights = library, weights
        self.indices = {p['id']: i for i, p in enumerate(library['patterns'])}

    def rank(self, expr, names, remaining):
        root = np.r_[Encoder().prepare(expr).local[expr].vector, np.float32(1)]
        scores = np.array([root @ self.weights[self.indices[name]] for name in names])
        if not np.isfinite(scores).all():
            return tuple(names)
        value = scores[:, 0] - .01 * np.exp2(np.clip(scores[:, 1], -30, 30)) / max(remaining, 1e-6)
        return tuple(names[i] for i in sorted(range(len(names)), key=lambda i: (-round(float(value[i]) / .001), names[i])))

    def save(self, directory, training):
        directory = Path(directory)
        directory.mkdir(parents=True, exist_ok=True)
        path = directory / 'pending.safetensors'
        write_tensors(path, {'weights': self.weights})
        checksum = sha(path)
        path.replace(directory / (checksum + '.safetensors'))
        manifest = {'schema': VERSION + '/selector', 'library': self.library['id'], 'features': FEATURES,
            'weights': checksum + '.safetensors', 'sha256': checksum, 'training': training, 'production_promoted': False}
        manifest['id'] = digest_json(manifest)
        atomic(directory / 'checkpoint.json', (json.dumps(manifest, indent=2) + '\n').encode())
        return manifest

    @classmethod
    def load(cls, directory, library):
        directory = Path(directory)
        m = load_json(directory / 'checkpoint.json')
        body = dict(m)
        ident = body.pop('id')
        if (digest_json(body) != ident or m['schema'] != VERSION + '/selector' or m['features'] != FEATURES
                or m['library'] != library['id'] or m['weights'] != m['sha256'] + '.safetensors'):
            raise ValueError('mined selector contract differs')
        path = directory / m['weights']
        if path.is_symlink() or sha(path) != m['sha256']:
            raise ValueError('mined selector checksum/path')
        return cls(library, read_tensors(path, {'weights': (len(library['patterns']), 97, 2)})['weights'])


def fit(library, rows):
    if not rows or any(row['split'] != 'train' for row in rows):
        raise ValueError('train-only mined selector observations required')
    weights = np.zeros((len(library['patterns']), 97, 2), np.float32)
    for i, pattern in enumerate(library['patterns']):
        eligible = [row for row in rows if row['pattern'] == pattern['id'] and not row['censored']]
        if not eligible:
            continue
        x = np.array([np.r_[Encoder().prepare(kernel.decode(row['expression_cbor'])).local[kernel.decode(row['expression_cbor'])].vector, 1.] for row in eligible], np.float64)
        y = np.array([[row['benefit'], np.log2(max(1e-6, row['seconds']))] for row in eligible], np.float64)
        weights[i] = np.linalg.solve(x.T @ x + .1 * np.eye(97), x.T @ y).astype(np.float32)
    return Selector(library, weights)
