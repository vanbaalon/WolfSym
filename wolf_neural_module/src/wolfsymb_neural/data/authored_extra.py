"""Bounded, resumable staging for the authored-extra collection; never a training loader.

plan:   size every family candidate in isolated workers, then allocate slots to the
        four leaf bands with a deterministic max-flow (8-11 per family). No solver
        decides membership; only construction size does.
build:  check each planned slot in an isolated worker (exact kernel equality,
        module sampling, and an independent domain-guarded Fraction check).
        A mathematical disagreement quarantines the whole family and blocks export.
export: compressed JSONL of checked records only, refused while anything is
        quarantined and (by default) while any slot is unresolved.
"""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED
from dataclasses import asdict
from fractions import Fraction
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import random
import sqlite3
import subprocess
import sys
import time

from .. import kernel
from ..check import evaluate_fraction, verify
from ..contracts import Budget
from ..errors import ResourceLimit, VerificationError
from ..measures import leaf_count
from ..serialization import canonical_json, digest_json
from . import authored_extra_families as F
from .benchmark_corpus_v2 import _exclusive
from .benchmark_v1 import renaming_fingerprint

VERSION = 'authored-extra-staging/1'
LIMITS = Budget(max_nodes=400_000, max_terms=400_000, max_coefficient_bits=1 << 17, max_power=256)
BANDS = ('control_under_100', '100_299', '300_999', '1000_10000')
QUOTAS = {'control_under_100': 100, '100_299': 150, '300_999': 150, '1000_10000': 100}
PER_FAMILY = (8, 11)
CASE_SECONDS = {'control_under_100': 30., '100_299': 60., '300_999': 120., '1000_10000': 300.}
SIZE_SECONDS = 60.
ROOT = Path(__file__).parents[1]
SOURCES = ('data/authored_extra.py', 'data/authored_extra_families.py', 'data/authored_extra_worker.py',
           'data/benchmark_v1.py', 'data/benchmark_corpus_v2.py', 'kernel.py', 'check.py', 'contracts.py',
           'measures.py', 'serialization.py', 'errors.py')


def band(leaves):
    if leaves < 100: return BANDS[0]
    if leaves < 300: return BANDS[1]
    if leaves < 1000: return BANDS[2]
    if leaves <= 10000: return BANDS[3]
    return 'stress_over_10000'


def slot_id(family, key):
    return f'{family}--{digest_json({"family": family, "key": key})[:12]}'


def _atomic(path, document):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix+'.tmp')
    temporary.write_text(canonical_json(document)+'\n'); temporary.replace(path)


def _append(path, document):
    with path.open('a') as stream:
        stream.write(canonical_json(document)+'\n'); stream.flush(); os.fsync(stream.fileno())


def identity():
    return {'schema': VERSION, 'families_version': F.VERSION, 'kernel': kernel.provenance(),
            'python': platform.python_version(),
            'sources': {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in SOURCES}}


def _pin(directory):
    path = directory/'identity.json'; current = identity()
    if path.exists() and json.loads(path.read_text()) != current:
        raise ValueError('authored-extra source/kernel/Python changed; choose a new directory')
    _atomic(path, current)
    return current


def _conditions(dom):
    return [{'kind': 'nonzero', 'expression': kernel.text(g), 'expression_cbor': kernel.encode(g), 'digest': key}
            for key, g in sorted(dom.guards.items())]


# ------------------------------------------------------------------ workers

def size_case(family, key, seconds=SIZE_SECONDS):
    kernel.ws.set_threads(1); started = time.monotonic()
    with kernel.ws.time_limit(seconds):
        item = F.candidate(family, key); made = item['build']()
        inp, ref = made['input'], made['reference']
        kernel.validate(inp, LIMITS); kernel.validate(ref, LIMITS)
        return {'family': family, 'key': key, 'method': item['method'], 'input_leaves': leaf_count(inp, LIMITS),
                'reference_leaves': leaf_count(ref, LIMITS), 'digest': kernel.digest(inp),
                'symbols': len(kernel.symbols(inp)), 'unique_nodes': int(kernel.node_stats(inp)[0]),
                'seconds': time.monotonic()-started}


def independent_check(before, after, guards, deadline):
    """Fraction evaluation on points where every captured divisor is nonzero."""
    variables = sorted({s for e in (before, after, *guards) for s in kernel.symbols(e)}, key=lambda s: s.name)
    nodes = {e: kernel.validate(e, LIMITS, deadline) for e in (before, after, *guards)}
    rng = random.Random(int(kernel.digest(before), 16)); checked = 0
    for attempt in range(256):
        deadline()
        point = {s: Fraction(rng.randint(-127, 127), rng.randint(1, 7)) for s in variables}
        try:
            if any(evaluate_fraction(g, point, budget=LIMITS, nodes=nodes[g], deadline=deadline) == 0 for g in guards): continue
            left = evaluate_fraction(before, point, budget=LIMITS, nodes=nodes[before], deadline=deadline)
            right = evaluate_fraction(after, point, budget=LIMITS, nodes=nodes[after], deadline=deadline)
        except ZeroDivisionError:
            continue
        if left != right:
            raise VerificationError('independent domain-guarded evaluation disagrees at '
                                    + ', '.join(f'{s.name}={point[s]}' for s in variables))
        checked += 1
        if checked == 8: return {'checker': 'authored-extra-domain-fraction/1', 'status': 'passed', 'points': 8, 'attempts': attempt+1}
    raise ResourceLimit('insufficient defined sample points; slot stays pending')


def check_case(family, key, seconds=60.):
    """Construct and verify one slot. VerificationError means a real disagreement."""
    started = time.monotonic()
    def remaining(): return max(1e-3, seconds-(time.monotonic()-started))
    def deadline():
        if time.monotonic()-started >= seconds: raise TimeoutError('authored-extra case deadline')
    kernel.ws.set_threads(1)
    group, _, _ = F.FAMILIES[family]
    with kernel.ws.time_limit(seconds):
        item = F.candidate(family, key); made = item['build']()
        before, after = made['input'], made['reference']
        input_conditions, reference_conditions = _conditions(made['input_dom']), _conditions(made['reference_dom'])
        guards = list(made['input_dom'].guards.values())+[g for k, g in made['reference_dom'].guards.items()
                                                           if k not in made['input_dom'].guards]
        check = verify(before, after, budget=LIMITS, samples=8, deadline=deadline)
        if not check.accepted:
            if check.kernel_verdict == 'false' or check.independent == 'failed':
                raise VerificationError(f'authored-extra reference rejected: {check.reason}')
            # The kernel may answer Unknown even for unequal inputs; an exact evaluation that
            # disagrees at a defined point is a proof of inequality and quarantines the family.
            independent_check(before, after, guards, deadline)
            raise ResourceLimit(f'authored-extra reference inconclusive: {check.reason}')
        independent = independent_check(before, after, guards, deadline)
        before_leaves, after_leaves = leaf_count(before, LIMITS), leaf_count(after, LIMITS)
    goal_forms = {'status': 'not_computed'}
    try:
        with kernel.ws.time_limit(min(30., remaining())):
            canonical = kernel.canonical_rational(before); factored = kernel.ws.factor(canonical)
            goal_forms = {'status': 'computed', 'canonical_quotient_leaves': leaf_count(canonical, LIMITS),
                          'factored_quotient_leaves': leaf_count(factored, LIMITS),
                          'canonical_key': kernel.digest(canonical)}
    except Exception as error:  # bounded diagnostic only; never part of correctness
        goal_forms = {'status': 'timeout_or_unsupported', 'reason': f'{type(error).__name__}'}
    keys = {'canonical_key': goal_forms.get('canonical_key'), 'renaming_key': None, 'renaming_status': 'not_computed'}
    if keys['canonical_key'] is not None:
        try:
            keys['renaming_key'] = renaming_fingerprint(canonical, seconds=min(10., remaining()))
            keys['renaming_status'] = 'computed'
        except ValueError as error:
            keys['renaming_status'] = 'unsupported_more_than_four_symbols' if 'four' in str(error) else f'unsupported: {error}'
        except Exception as error:
            keys['renaming_status'] = f'unresolved_{type(error).__name__}'
    stratum = band(before_leaves)
    minimum = min(before_leaves, after_leaves, goal_forms.get('canonical_quotient_leaves', math.inf),
                  goal_forms.get('factored_quotient_leaves', math.inf))
    row = {
        'schema': VERSION, 'purpose': 'authored_extra_engineering_only', 'split': 'unassigned', 'training_admitted': False,
        'slot': slot_id(family, key), 'family': family, 'key': key,
        'ancestry': {'group': group, 'family': family, 'related_existing': F.related(family)},
        'authoring': {'author': 'assistant', 'method': item['method'], 'phenomenon': item['phenomenon'],
                      'reference_role': item['reference_role'], 'reference_method': made['reference_method'],
                      'reference_claim': 'equivalent_or_best_known_representation_not_global_optimum'},
        'construction': {'families_version': F.VERSION, 'params': item['params'], 'written_input': made['written_input'],
                         'written_reference': made['written_reference'], 'operations': made['operations'],
                         'source_sha256': hashlib.sha256((ROOT/'data/authored_extra_families.py').read_bytes()).hexdigest()},
        'expression_cbor': kernel.encode(before), 'reference_cbor': kernel.encode(after),
        'digest': kernel.digest(before), 'reference_digest': kernel.digest(after),
        'conditions': {'input': input_conditions, 'reference': reference_conditions,
                       'captured': 'divisors recorded before core normalization'},
        'keys': keys,
        'size': {'input_leaves': before_leaves, 'reference_leaves': after_leaves, 'stratum': stratum,
                 'symbols': len(kernel.symbols(before)), 'unique_nodes': int(kernel.node_stats(before)[0])},
        'goal_forms': {**{k: v for k, v in goal_forms.items() if k != 'canonical_key'},
                       'minimum_leaf_form_differs_from_factored_quotient':
                           goal_forms.get('factored_quotient_leaves') is not None and goal_forms['factored_quotient_leaves'] != minimum},
        'checks': {'exact_kernel': {'status': check.kernel_verdict, 'trust': check.trust},
                   'module_sampler': {'status': check.independent, 'samples': check.samples, 'checker': check.checker_version},
                   'independent_endpoint': independent},
        'review': {'normalized_identity': before == after, 'reference_smaller': after_leaves < before_leaves,
                   'human_review': 'pending', 'global_optimality': 'not_claimed'},
    }
    row['id'] = digest_json(row)
    return row


def validate_row(row, slot):
    document = dict(row); ident = document.pop('id')
    if digest_json(document) != ident: raise ValueError(f'authored-extra record checksum mismatch: {slot["slot"]}')
    if row['schema'] != VERSION or row['slot'] != slot['slot'] or row['family'] != slot['family'] or row['key'] != slot['key']:
        raise ValueError(f'authored-extra slot mismatch: {slot["slot"]}')
    if row['training_admitted'] or row['split'] != 'unassigned' or row['purpose'] != 'authored_extra_engineering_only':
        raise ValueError('staged authored-extra records cannot be promoted by relabeling')
    if row['checks']['exact_kernel']['status'] != 'true' or row['checks']['independent_endpoint']['status'] != 'passed':
        raise ValueError(f'authored-extra record lacks passing checks: {slot["slot"]}')
    return row


def _run_worker(request, timeout, inprocess):
    if inprocess:
        from .authored_extra_worker import handle
        return handle(request)
    try:
        run = subprocess.run([sys.executable, '-m', 'wolfsymb_neural.data.authored_extra_worker'], input=json.dumps(request),
                             capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return {'error': 'worker_timeout', 'retry_same_slot': True}
    if run.returncode: return {'error': f'worker exited {run.returncode}: {run.stderr[-400:]}', 'retry_same_slot': True}
    return json.loads(run.stdout)


def _pool_loop(tasks, run_one, on_result, *, workers, seconds, beat, skip=lambda task: False, limit=None):
    """Submit tasks while time remains; the main thread is the only writer.

    beat() runs after every completion and at least once a minute while workers
    are busy, so checkpoints are never more than five minutes apart.
    """
    started = time.monotonic(); pending = list(tasks); running = {}; submitted = 0
    with ThreadPoolExecutor(max_workers=workers) as pool:
        while pending or running:
            while pending and len(running) < workers and (limit is None or submitted < limit):
                left = seconds-(time.monotonic()-started)
                if left < 30.: pending = []; break
                task = pending.pop(0)
                if skip(task): continue
                task = {**task, 'timeout': min(task['timeout'], left)}
                running[pool.submit(run_one, task)] = task; submitted += 1
            if not running: break
            finished, _ = wait(running, timeout=60., return_when=FIRST_COMPLETED)
            for future in finished:
                task = running.pop(future); on_result(task, future.result())
            beat()
    beat()
    return submitted


# ------------------------------------------------------------------- planning

def _validate_job(workers, seconds):
    if type(workers) is not int or not 1 <= workers <= 8: raise ValueError('use one to eight workers')
    if isinstance(seconds, bool) or not math.isfinite(seconds) or not 0 < seconds <= 3600:
        raise ValueError('authored-extra job must last at most one hour')


def plan(directory, *, workers=8, seconds=3600, families=None, inprocess=False):
    _validate_job(workers, seconds); directory = Path(directory)
    with _exclusive(directory):
        _pin(directory)
        if (directory/'plan.json').exists(): return json.loads((directory/'plan.json').read_text())
        names = list(families or F.FAMILIES); tasks = []; listing_errors = []
        for family in names:
            try: keys = [c['key'] for c in F.candidates(family)]
            except Exception as error: listing_errors.append({'family': family, 'error': repr(error)}); continue
            for key in keys:
                path = directory/'sizes'/f'{slot_id(family, key)}.json'
                if not path.exists(): tasks.append({'family': family, 'key': key, 'path': path, 'timeout': SIZE_SECONDS+15})

        def run_one(task):
            return _run_worker({'mode': 'size', 'family': task['family'], 'key': task['key'], 'seconds': SIZE_SECONDS},
                               task['timeout'], inprocess)

        def on_result(task, result):
            # Failures (including timeouts) are recorded and excluded from allocation, never retried silently.
            _atomic(task['path'], result['row'] if 'row' in result else
                    {'family': task['family'], 'key': task['key'], 'error': result.get('error', 'unknown')})
            _append(directory/'size_attempts.jsonl', {'family': task['family'], 'key': task['key'],
                                                      'status': 'sized' if 'row' in result else 'failed', 'detail': result.get('error')})
        beat = lambda: _atomic(directory/'checkpoint.json', {'phase': 'sizing', 'time': time.time(),
                                                             'sized': len(list((directory/'sizes').glob('*.json')))})
        _pool_loop(tasks, run_one, on_result, workers=workers, seconds=seconds, beat=beat)
        sizes = []
        for family in names:
            for key in ([c['key'] for c in F.candidates(family)] if family not in {e['family'] for e in listing_errors} else []):
                path = directory/'sizes'/f'{slot_id(family, key)}.json'
                if not path.exists():
                    _atomic(directory/'checkpoint.json', {'phase': 'sizing_incomplete', 'time': time.time()})
                    return {'status': 'sizing_incomplete', 'resume': 'rerun plan in the same directory'}
                sizes.append(json.loads(path.read_text()))
        document = allocate(sizes, listing_errors)
        _atomic(directory/'plan.json', document)
        return document


def _maxflow_allocate(supply, families, quotas, bounds):
    """supply[(family, band)] = available count; bounds[family] = (lower, upper)."""
    nodes = ['S', 'T']+[f'f:{f}' for f in families]+[f'b:{b}' for b in BANDS]
    cap = defaultdict(int)
    for (family, b), count in supply.items(): cap[(f'f:{family}', f'b:{b}')] = count
    for b in BANDS: cap[(f'b:{b}', 'T')] = quotas[b]
    flow = defaultdict(int)
    def augment():
        parent = {'S': None}; queue = ['S']
        while queue and 'T' not in parent:
            u = queue.pop(0)
            for v in nodes:
                if v not in parent and cap[(u, v)]-flow[(u, v)]+flow[(v, u)] > 0:
                    parent[v] = u; queue.append(v)
        if 'T' not in parent: return 0
        path = []; v = 'T'
        while parent[v] is not None: path.append((parent[v], v)); v = parent[v]
        amount = min(cap[e]-flow[e]+flow[(e[1], e[0])] for e in path)
        for u, v in path:
            back = min(amount, flow[(v, u)]); flow[(v, u)] -= back; flow[(u, v)] += amount-back
        return amount
    available = {f: sum(c for (g, _), c in supply.items() if g == f) for f in families}
    for stage in (0, 1):
        for f in families: cap[('S', f'f:{f}')] = min(bounds[f][stage], available[f])
        while augment(): pass
    return {(f, b): flow[(f'f:{f}', f'b:{b}')]-flow[(f'b:{b}', f'f:{f}')] for f in families for b in BANDS}


def allocate(sizes, listing_errors=()):
    errors = [s for s in sizes if 'error' in s]
    # Inputs that core normalization reduces to <= 2 leaves carry no difficulty; list, never count them.
    erased = sorted(slot_id(s['family'], s['key']) for s in sizes if 'error' not in s and s['input_leaves'] <= 2)
    usable = sorted((s for s in sizes if 'error' not in s and s['input_leaves'] > 2 and band(s['input_leaves']) in BANDS),
                    key=lambda s: (s['family'], s['key']))
    seen, duplicates, unique = {}, [], []
    for s in usable:
        if s['digest'] in seen: duplicates.append({'slot': slot_id(s['family'], s['key']), 'same_as': seen[s['digest']]}); continue
        seen[s['digest']] = slot_id(s['family'], s['key']); unique.append(s)
    families = sorted({s['family'] for s in unique})
    by = defaultdict(list)
    for s in unique: by[(s['family'], band(s['input_leaves']))].append(s)
    supply = {k: len(v) for k, v in by.items()}
    counts = _maxflow_allocate(supply, families, QUOTAS, {f: PER_FAMILY for f in families})
    # Quota-neutral exchanges so each family can include its individually authored literal:
    # family f moves one slot into its literal's band while family g moves one slot out.
    literal = {}
    for s in unique:
        if s['method'] == 'assistant_authored_literal': literal.setdefault(s['family'], s)
    lband = {f: band(s['input_leaves']) for f, s in literal.items()}
    for f in families:
        if f not in literal or counts[(f, lband[f])] >= 1: continue
        L = lband[f]; moved = False
        for b in BANDS:
            if b == L or counts[(f, b)] == 0: continue
            for g in families:
                keep = 2 if lband.get(g) == L else 1
                if g != f and counts[(g, L)] >= keep and supply.get((g, b), 0)-counts[(g, b)] >= 1:
                    counts[(f, b)] -= 1; counts[(f, L)] += 1; counts[(g, L)] -= 1; counts[(g, b)] += 1; moved = True; break
            if moved: break
    slots = []
    for (family, b), k in sorted(counts.items()):
        if k <= 0: continue
        pool = sorted(by[(family, b)], key=lambda s: (s['input_leaves'], s['key']))
        first = [s for s in pool if literal.get(family) is s]
        rest = [s for s in pool if literal.get(family) is not s]
        need = k-len(first)
        chosen = first+[rest[min(len(rest)-1, int((i+0.5)*len(rest)/need))] for i in range(need)]
        for s in chosen:
            slots.append({'slot': slot_id(family, s['key']), 'family': family, 'key': s['key'], 'band': b,
                          'input_leaves': s['input_leaves'], 'method': s['method']})
    slots.sort(key=lambda s: s['slot'])
    if len({s['slot'] for s in slots}) != len(slots): raise ValueError('allocation selected one candidate twice')
    totals = Counter(s['band'] for s in slots); per_family = Counter(s['family'] for s in slots)
    return {'schema': VERSION+'/plan', 'slots': slots, 'band_totals': {b: totals.get(b, 0) for b in BANDS},
            'band_shortages': {b: QUOTAS[b]-totals.get(b, 0) for b in BANDS if totals.get(b, 0) < QUOTAS[b]},
            'per_family': dict(sorted(per_family.items())), 'families': len(per_family),
            'families_below_8': sorted(f for f, c in per_family.items() if c < PER_FAMILY[0]),
            'candidates_sized': len(sizes), 'candidates_failed_to_build': [{k: e[k] for k in ('family', 'key', 'error')} for e in errors],
            'stress_over_10000_excluded': sum(1 for s in sizes if 'error' not in s and band(s['input_leaves']) not in BANDS),
            'exact_input_duplicates_removed': duplicates, 'erased_by_normalization': erased, 'listing_errors': list(listing_errors),
            'literals_selected': sum(s['method'] == 'assistant_authored_literal' for s in slots),
            'policy': 'construction size only; deterministic max-flow with 8-11 slots per family; no solver outcome used',
            'plan_digest': digest_json([(s['slot'], s['band']) for s in slots])}


def write_plan(directory, slots):
    """Test/maintenance helper: pin identity and write an explicit plan."""
    directory = Path(directory); _pin(directory)
    _atomic(directory/'plan.json', {'schema': VERSION+'/plan', 'slots': slots, 'plan_digest': digest_json([(s['slot'], s['band']) for s in slots])})


# --------------------------------------------------------------------- build

def _load_plan(directory):
    path = directory/'plan.json'
    if not path.exists(): raise ValueError('no plan; run plan first')
    document = json.loads(path.read_text())
    if document['plan_digest'] != digest_json([(s['slot'], s['band']) for s in document['slots']]): raise ValueError('plan digest mismatch')
    return document


def _record_path(directory, slot): return directory/'slots'/f'{slot["slot"]}.json'


def _quarantined(directory):
    return {p.stem for p in (directory/'quarantine').glob('*.json')} if (directory/'quarantine').exists() else set()


def build(directory, *, workers=8, seconds=3600, inprocess=False, limit=None):
    _validate_job(workers, seconds); directory = Path(directory)
    with _exclusive(directory):
        _pin(directory); document = _load_plan(directory); quarantined = _quarantined(directory); tasks = []
        for slot in document['slots']:
            path = _record_path(directory, slot)
            if path.exists(): validate_row(json.loads(path.read_text()), slot); continue
            if slot['family'] in quarantined: continue
            tasks.append({**slot, 'timeout': CASE_SECONDS[slot['band']]+30})

        def run_one(task):
            return _run_worker({'mode': 'check', 'family': task['family'], 'key': task['key'],
                                'seconds': max(1., task['timeout']-30)}, task['timeout'], inprocess)

        def on_result(task, result):
            if task['family'] in _quarantined(directory): status = 'skipped_family_quarantined'
            elif 'row' in result:
                _atomic(_record_path(directory, task), validate_row(result['row'], task)); status = 'checked'
            elif result.get('quarantine'):
                _atomic(directory/'quarantine'/f'{task["family"]}.json', {'slot': task['slot'], 'key': task['key'], 'detail': result})
                status = 'quarantined'
            else: status = 'unresolved'
            _append(directory/'attempts.jsonl', {'slot': task['slot'], 'family': task['family'], 'key': task['key'],
                                                 'status': status, 'error': result.get('error'), 'time': time.time()})
        beat = lambda: _atomic(directory/'checkpoint.json', {'phase': 'checking', 'time': time.time(), **_counts(directory, document)})
        _pool_loop(tasks, run_one, on_result, workers=workers, seconds=seconds, beat=beat,
                   skip=lambda task: task['family'] in _quarantined(directory), limit=limit)
        report = status(directory)
        _atomic(directory/'summary.json', report)
        return report


def _counts(directory, document):
    checked = sum(_record_path(directory, s).exists() for s in document['slots'])
    return {'planned': len(document['slots']), 'checked': checked, 'quarantined_families': sorted(_quarantined(directory))}


def status(directory):
    directory = Path(directory); document = _load_plan(directory); rows = []
    for slot in document['slots']:
        path = _record_path(directory, slot)
        if path.exists(): rows.append(validate_row(json.loads(path.read_text()), slot))
    attempts = [json.loads(l) for l in (directory/'attempts.jsonl').read_text().splitlines()] if (directory/'attempts.jsonl').exists() else []
    last = {}
    for a in attempts: last[a['slot']] = a
    checked = {r['slot'] for r in rows}
    return {'schema': 'authored-extra-summary/1', 'planned': len(document['slots']), 'checked': len(rows),
            'complete': len(rows) == len(document['slots']) and not _quarantined(directory),
            'quarantined_families': sorted(_quarantined(directory)),
            'unresolved': sorted(s for s, a in last.items() if s not in checked and a['status'] == 'unresolved'),
            'size_strata': dict(Counter(r['size']['stratum'] for r in rows)),
            'methods': dict(Counter(r['authoring']['method'] for r in rows)),
            'families': len({r['family'] for r in rows}), 'training_admitted': 0,
            'status': 'checked_engineering_staging_only', 'human_review': 'pending'}


def load_rows(directory):
    directory = Path(directory); document = _load_plan(directory)
    return [validate_row(json.loads(_record_path(directory, s).read_text()), s) for s in document['slots'] if _record_path(directory, s).exists()]


def export(directory, *, partial=False):
    directory = Path(directory)
    with _exclusive(directory):
        if json.loads((directory/'identity.json').read_text()) != identity(): raise ValueError('environment differs from recorded identity')
        if _quarantined(directory): raise VerificationError('quarantined family blocks export')
        document = _load_plan(directory); rows = load_rows(directory)
        if len(rows) != len(document['slots']) and not partial: raise ValueError('collection incomplete; resume build or export with partial=True')
        out = directory/'export'; out.mkdir(exist_ok=True)
        raw = ''.join(canonical_json(r)+'\n' for r in sorted(rows, key=lambda r: r['slot'])).encode()
        with open(out/'authored_extra_500.jsonl.gz', 'wb') as stream:
            with gzip.GzipFile(fileobj=stream, mode='wb', mtime=0) as gz: gz.write(raw)
        manifest = {'schema': VERSION+'/export', 'status': 'complete' if len(rows) == len(document['slots']) else 'incomplete_partial_export',
                    'records': len(rows), 'planned': len(document['slots']), 'jsonl_sha256': hashlib.sha256(raw).hexdigest(),
                    'gzip_sha256': hashlib.sha256((out/'authored_extra_500.jsonl.gz').read_bytes()).hexdigest(),
                    'plan_digest': document['plan_digest'], 'identity_sha256': digest_json(identity()),
                    'split': 'unassigned', 'training_admitted': 0, 'purpose': 'authored_extra_engineering_only'}
        _atomic(out/'manifest.json', manifest)
        return manifest


# --------------------------------------------------------------- review sheet

def review(directory, output):
    rows = load_rows(directory); by = defaultdict(list)
    for r in rows: by[r['family']].append(r)
    lines = ['# Review sheet: authored-extra candidate collection', '',
             'Status: assistant-designed; **human review pending**. Every row passed exact kernel equality and eight '
             'independent domain-guarded Fraction evaluations. References are equivalent or best-known representations, '
             'not global optima. All records are `split="unassigned"` and `training_admitted=false`.', '',
             'Large inputs are shown by construction (family, parameters, operations); small ones by written text.', '']
    for family in sorted(by):
        group = F.FAMILIES[family][0]; items = sorted(by[family], key=lambda r: r['size']['input_leaves'])
        links = ', '.join(f"{x['lineage']} ({x['partition']}, {x['relation']})" for x in F.related(family)) or 'none declared'
        lines += [f'## {family}', '', f'Ancestry group `{group}`; declared kinship to existing lineages: {links}.', '',
                  f'Phenomenon: {items[0]["authoring"]["phenomenon"] if items else ""}', '',
                  '| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |', '|---|---|---|---|---|---|---|']
        for r in items:
            c = r['construction']
            shown_in = c['written_input'] or (kernel.text(kernel.decode(r['expression_cbor'])) if r['size']['input_leaves'] <= 60 else
                                              f"construction {json.dumps(c['params'])}" + (f"; ops {c['operations']}" if c['operations'] else ''))
            ref = kernel.decode(r['reference_cbor']); ref_text = c['written_reference'] or kernel.text(ref)
            if len(ref_text) > 140: ref_text = f"({r['size']['reference_leaves']} leaves; {r['authoring']['reference_method']})"
            shown_in = shown_in if len(shown_in) <= 160 else shown_in[:157]+'...'
            esc = lambda t: t.replace('|', '\\|')
            lines.append(f"| `{r['slot'].split('--')[1]}` | {esc(r['key'])} | {'literal' if r['authoring']['method'] == 'assistant_authored_literal' else 'procedural'} "
                         f"| {r['size']['input_leaves']} → {r['size']['reference_leaves']} | {r['authoring']['reference_role']} | `{esc(shown_in)}` | `{esc(ref_text)}` |")
        lines.append('')
    Path(output).write_text('\n'.join(lines)+'\n')
    return len(rows)


# ------------------------------------------------------------------ audit

def _union_find():
    parent = {}
    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x: parent[x] = parent[parent[x]]; x = parent[x]
        return x
    def union(a, b): parent[find(a)] = find(b)
    return find, union, parent


def audit(directory, *, authored=(), corpora=(), gardens=()):
    """Compare keys only; never simplify frozen evaluation inputs."""
    directory = Path(directory); rows = load_rows(directory); document = _load_plan(directory)
    report = {'schema': 'authored-extra-audit/1', 'records': len(rows), 'planned': len(document['slots']),
              'size_strata': {b: sum(r['size']['stratum'] == b for r in rows) for b in BANDS}, 'quotas': QUOTAS,
              'methods': dict(Counter(r['authoring']['method'] for r in rows)),
              'families': len({r['family'] for r in rows}), 'per_family': dict(sorted(Counter(r['family'] for r in rows).items())),
              'reference_roles': dict(Counter(r['authoring']['reference_role'] for r in rows)),
              'reference_smaller': sum(r['review']['reference_smaller'] for r in rows),
              'normalized_identity_controls': sum(r['review']['normalized_identity'] for r in rows),
              'minimum_leaf_form_differs_from_factored_quotient': sum(r['goal_forms']['minimum_leaf_form_differs_from_factored_quotient'] for r in rows),
              'goal_form_status': dict(Counter(r['goal_forms']['status'] for r in rows)),
              'renaming_status': dict(Counter(r['keys']['renaming_status'] for r in rows))}
    digests, canon, ren = defaultdict(list), defaultdict(list), defaultdict(list)
    for r in rows:
        digests[r['digest']].append(r['slot'])
        if r['keys']['canonical_key']: canon[r['keys']['canonical_key']].append(r['slot'])
        if r['keys']['renaming_key']: ren[r['keys']['renaming_key']].append(r['slot'])
    groups = lambda d: [sorted(v) for v in d.values() if len(v) > 1]
    report['within_collection'] = {
        'distinct_input_structures': len(digests), 'structural_duplicates': groups(digests),
        'exact_equivalence_keys': len(canon), 'exact_equivalence_collisions': groups(canon),
        'renaming_keys': len(ren), 'renaming_collisions': groups(ren),
        'note': 'structural identity, exact Q-equivalence and construction ancestry are reported separately'}
    find, union, parent = _union_find()
    for r in rows:
        union(f"family:{r['family']}", f"group:{r['ancestry']['group']}")
        for link in r['ancestry']['related_existing']:
            if link['conservative_link']: union(f"group:{r['ancestry']['group']}", f"existing:{link['lineage']}:{link['partition']}")
    components = defaultdict(set)
    for node in list(parent): components[find(node)].add(node)
    comp = [sorted(c) for c in components.values() if any(n.startswith('family:') for n in c)]
    report['ancestry'] = {
        'construction_families': len({r['family'] for r in rows}), 'ancestry_groups': len({r['ancestry']['group'] for r in rows}),
        'conservative_components': len(comp),
        'components_linked_to_existing_lineages': [c for c in comp if any(n.startswith('existing:') for n in c)],
        'components_linked_to_frozen_test_lineages': [c for c in comp if any(n.startswith('existing:') and n.endswith(':test') for n in c)],
        'shared_theme_links_not_merged': sorted({(r['family'], l['lineage'], l['partition']) for r in rows
                                                 for l in r['ancestry']['related_existing'] if not l['conservative_link']}),
        'policy': 'same_mechanism/special_case/generalization links merge groups; shared themes are listed only'}
    overlaps = {'authored': [], 'frozen_corpora': [], 'gardens': []}
    my_digest, my_canon, my_ren = set(digests), set(canon), set(ren)
    for path in map(Path, authored):
        keys = {'digest': set(), 'reference_digest': set(), 'family_key': set(), 'canonical': set()}
        files = sorted(p for p in path.glob('*-*.json'))
        for p in files:
            row = json.loads(p.read_text())
            keys['digest'].add(row['digest']); keys['reference_digest'].add(row.get('reference_digest'))
            if row.get('family_key'): keys['family_key'].add(row['family_key'])
            try:
                with kernel.ws.time_limit(20): keys['canonical'].add(kernel.digest(kernel.canonical_rational(kernel.decode(row['expression_cbor']))))
            except Exception: pass
        overlaps['authored'].append({'collection': str(path.name), 'records_read': len(files),
                                     'structural_overlap': sorted(s for d in my_digest & (keys['digest'] | keys['reference_digest']) for s in digests[d]),
                                     'exact_equivalence_overlap': sorted(s for k in my_canon & keys['canonical'] for s in canon[k]),
                                     'renaming_overlap': sorted(s for k in my_ren & keys['family_key'] for s in ren[k]),
                                     'canonical_keys_computed_for_existing_authored': len(keys['canonical'])})
    for path in map(Path, corpora):
        manifest = json.loads((path/'manifest.json').read_text()); fam_ids, structural, read = set(), set(), 0
        for split, shard in manifest['shards'].items():
            shard_path = path/shard['path']
            if hashlib.sha256(shard_path.read_bytes()).hexdigest() != shard['sha256']: raise ValueError('frozen shard checksum mismatch')
            with gzip.open(shard_path, 'rt') as stream:
                for line in stream:
                    row = json.loads(line); read += 1; fam_ids.add(row['family_id'])
                    if row.get('digest'): structural.add(row['digest'])
        overlaps['frozen_corpora'].append({'corpus_id': manifest.get('corpus_id'), 'rows_read': read,
                                           'renaming_overlap': sorted(s for k in my_ren & fam_ids for s in ren[k]),
                                           'structural_overlap': sorted(s for d in my_digest & structural for s in digests[d]),
                                           'solver_called_on_frozen_inputs': False,
                                           'limitation': 'frozen keys cover at most four symbols; records with more symbols cannot share their renaming key'})
    for path in map(Path, gardens):
        db = sqlite3.connect(f'file:{(path/"garden.sqlite").resolve()}?mode=ro&immutable=1', uri=True)
        try: canonical = {row[0] for row in db.execute('SELECT canonical FROM families')}
        except sqlite3.Error as error: overlaps['gardens'].append({'garden': path.name, 'error': str(error)}); continue
        finally: db.close()
        overlaps['gardens'].append({'garden': path.name, 'seed_families': len(canonical),
                                    'exact_equivalence_overlap': sorted(s for k in my_canon & canonical for s in canon[k])})
    report['overlaps'] = overlaps
    attempts = [json.loads(l) for l in (directory/'attempts.jsonl').read_text().splitlines()] if (directory/'attempts.jsonl').exists() else []
    report['verification'] = {'attempts': len(attempts), 'attempt_status': dict(Counter(a['status'] for a in attempts)),
                              'quarantined_families': sorted(_quarantined(directory)),
                              'unresolved_slots': status(directory)['unresolved'],
                              'exact_kernel_passed': sum(r['checks']['exact_kernel']['status'] == 'true' for r in rows),
                              'independent_passed': sum(r['checks']['independent_endpoint']['status'] == 'passed' for r in rows)}
    report['release'] = {'training_admitted': 0, 'split': 'unassigned', 'human_review': 'pending',
                         'independence': 'zero key overlap does not establish independence; see ancestry components'}
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(prog='python -m wolfsymb_neural.data.authored_extra')
    sub = parser.add_subparsers(dest='command', required=True)
    for name in ('plan', 'build'):
        p = sub.add_parser(name); p.add_argument('directory', type=Path)
        p.add_argument('--workers', type=int, default=8); p.add_argument('--seconds', type=float, default=3600.)
    sub.add_parser('status').add_argument('directory', type=Path)
    p = sub.add_parser('export'); p.add_argument('directory', type=Path); p.add_argument('--partial', action='store_true')
    p = sub.add_parser('review'); p.add_argument('directory', type=Path); p.add_argument('output', type=Path)
    p = sub.add_parser('audit'); p.add_argument('directory', type=Path); p.add_argument('--authored', nargs='*', default=[])
    p.add_argument('--corpus', nargs='*', default=[]); p.add_argument('--garden', nargs='*', default=[]); p.add_argument('--output', type=Path)
    args = parser.parse_args(argv)
    if args.command == 'plan': result = plan(args.directory, workers=args.workers, seconds=args.seconds)
    elif args.command == 'build': result = build(args.directory, workers=args.workers, seconds=args.seconds)
    elif args.command == 'status': result = status(args.directory)
    elif args.command == 'export': result = export(args.directory, partial=args.partial)
    elif args.command == 'review': result = {'rows': review(args.directory, args.output)}
    else:
        result = audit(args.directory, authored=args.authored, corpora=args.corpus, gardens=args.garden)
        if args.output: _atomic(args.output, result)
    if args.command == 'plan' and 'slots' in result: result = {k: v for k, v in result.items() if k != 'slots'}
    print(json.dumps(result, indent=2)[:20000])


if __name__ == '__main__':
    main()
