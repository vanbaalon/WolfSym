"""Notebook-inspired multi-step collection: plan (teach), select, verify, export.

plan:    in isolated workers, build each construction, find a multi-step trace with
         the state-limited native teacher (re-executed in Python), and measure what
         one-shot root operations and single catalogue actions achieve.
select:  deterministic, diversity-capped choice of non-trivial candidates only
         (>= 2 steps, strictly better than every one-shot op and single action).
build:   verify each selected record: replay of the stored trace, exact kernel
         equality of input and endpoint, independent domain-guarded Fraction
         evaluation. A disagreement quarantines the family and blocks export.
"""
import argparse
from collections import Counter, defaultdict
import gzip
import hashlib
import json
import math
from pathlib import Path
import platform
import time

from .. import kernel
from ..check import verify
from ..errors import ResourceLimit, VerificationError
from ..measures import leaf_count
from ..serialization import canonical_json, digest_json
from . import multistep_families as F
from . import multistep_strategy as M
from .authored_extra import _append, _atomic, _pool_loop, _validate_job, independent_check
from .benchmark_corpus_v2 import _exclusive
from .benchmark_v1 import renaming_fingerprint

VERSION = 'authored-multistep-staging/1'
TARGET, CAP, MIN_STEPS = 500, 26, 2
ROOT = Path(__file__).parents[1]
SOURCES = ('data/authored_multistep.py', 'data/multistep_families.py', 'data/multistep_strategy.py', 'data/authored_extra.py',
           'data/authored_extra_families.py', 'actions/__init__.py', 'search/native.py', 'kernel.py', 'check.py', 'contracts.py',
           'measures.py', 'serialization.py')
CATALOGUE = 'local/arxiv-motif-extraction-v1/motif_catalogue.json'


def slot_id(family, key): return f'{family}--{digest_json({"family": family, "key": key})[:12]}'


def identity():
    return {'schema': VERSION, 'families_version': F.VERSION, 'kernel': kernel.provenance(), 'python': platform.python_version(),
            'native': kernel.ws._core.neural.capabilities() if hasattr(kernel.ws._core, 'neural') else None,
            'sources': {n: hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in SOURCES}}


def _pin(directory):
    path = directory/'identity.json'; current = json.loads(json.dumps(identity()))   # tuples compare as stored lists
    if path.exists() and json.loads(path.read_text()) != current: raise ValueError('source/kernel/Python changed; choose a new directory')
    _atomic(path, current)


def _guards(dom):
    return [{'kind': 'nonzero', 'expression': kernel.text(g), 'expression_cbor': kernel.encode(g), 'digest': k} for k, g in sorted(dom.guards.items())]


def inspiration(motifs, catalogue):
    out = []
    for i in motifs:
        m = catalogue[i]
        out.append({'motif_index': i, 'arxiv': m['arxiv'], 'notebook': m['notebook'], 'motif': m['motif'], 'confidence': m['confidence']})
    return out


# ------------------------------------------------------------------- plan

def plan_case(family, key, seconds=120.):
    """Construct, teach and score one candidate (no admission decision)."""
    kernel.ws.set_threads(1); started = time.monotonic()
    with kernel.ws.time_limit(seconds):
        item = F.candidate(family, key); built = item['build']()
        if built is None: return {'family': family, 'key': key, 'error': 'construction_rejected'}
        initial = built['input']
        action_conditions = kernel.conditions(initial, M.BUDGET)
        final, steps, source = M.teach(initial, action_conditions)
        hint = None
        if built.get('hint'):
            S_ = M.Strategy(initial, action_conditions)
            try: built['hint'](S_); hint = {'final_leaves': leaf_count(S_.state, M.BUDGET), 'steps': len(S_.steps)}
            except ValueError as error: hint = {'error': str(error)}
        score = M.difficulty(initial, final, action_conditions, seconds=60.)
    return {'family': family, 'key': key, 'slot': slot_id(family, key), 'input_digest': kernel.digest(initial),
            'final_digest': kernel.digest(final), 'steps': steps, 'teacher': source, 'difficulty': score, 'hint': hint,
            'uphill_steps': sum(s['leaves_after'] > s['leaves_before'] for s in steps), 'seconds': time.monotonic()-started}


def nontrivial(row):
    d = row.get('difficulty') or {}
    return ('error' not in row and len(row['steps']) >= MIN_STEPS and d.get('beats_one_shot') and d.get('beats_single_action')
            and d.get('single_action_scan_complete'))


def plan(directory, *, workers=8, seconds=3600, inprocess=False):
    _validate_job(workers, seconds); directory = Path(directory)
    with _exclusive(directory):
        _pin(directory); tasks = []
        for family in F.FAMILIES:
            for item in F.candidates(family):
                path = directory/'plans'/f'{slot_id(family, item["key"])}.json'
                if not path.exists(): tasks.append({'family': family, 'key': item['key'], 'path': path, 'timeout': 220.})
        def run_one(task):
            return _worker({'mode': 'plan', 'family': task['family'], 'key': task['key'], 'seconds': 190.}, task['timeout'], inprocess)
        def on_result(task, result):
            _atomic(task['path'], result.get('row') or {'family': task['family'], 'key': task['key'], 'error': result.get('error', 'unknown')})
            _append(directory/'plan_attempts.jsonl', {'family': task['family'], 'key': task['key'], 'status': 'planned' if 'row' in result else 'failed',
                                                      'error': result.get('error'), 'time': time.time()})
        beat = lambda: _atomic(directory/'checkpoint.json', {'phase': 'planning', 'time': time.time(),
                                                             'planned': len(list((directory/'plans').glob('*.json')))})
        _pool_loop(tasks, run_one, on_result, workers=workers, seconds=seconds, beat=beat)
        remaining = sum(1 for f in F.FAMILIES for c in F.candidates(f) if not (directory/'plans'/f'{slot_id(f, c["key"])}.json').exists())
        if remaining: return {'status': 'planning_incomplete', 'remaining': remaining}
        rows = [json.loads(p.read_text()) for p in sorted((directory/'plans').glob('*.json'))]
        document = select(rows)
        _atomic(directory/'selection.json', document)
        return {k: v for k, v in document.items() if k != 'slots'}


def select(rows):
    eligible = [r for r in rows if nontrivial(r)]
    seen, unique, duplicates = set(), [], []
    for r in sorted(eligible, key=lambda r: (r['family'], r['key'])):
        if r['input_digest'] in seen: duplicates.append(r['slot']); continue
        seen.add(r['input_digest']); unique.append(r)
    by = defaultdict(list)
    for r in unique: by[r['family']].append(r)
    for family in by:   # prefer longer strategies, then a spread of sizes
        by[family].sort(key=lambda r: (-min(len(r['steps']), 4), r['difficulty']['initial_leaves'], r['key']))
    chosen, rank = [], 0
    while len(chosen) < TARGET and any(len(v) > rank for v in by.values()) and rank < CAP:
        for family in sorted(by):
            if len(chosen) < TARGET and len(by[family]) > rank: chosen.append(by[family][rank])
        rank += 1
    slots = sorted(({'slot': r['slot'], 'family': r['family'], 'key': r['key'], 'steps': len(r['steps'])} for r in chosen), key=lambda s: s['slot'])
    reasons = Counter()
    for r in rows:
        if 'error' in r: reasons['construction_or_teacher_error'] += 1
        elif not nontrivial(r):
            d = r['difficulty']
            reasons['fewer_than_two_steps' if len(r['steps']) < MIN_STEPS else 'one_shot_root_op_as_good' if not d['beats_one_shot']
                    else 'single_action_as_good' if not d['beats_single_action'] else 'single_action_scan_incomplete'] += 1
    return {'schema': VERSION+'/selection', 'slots': slots, 'selected': len(slots), 'target': TARGET, 'shortage': max(0, TARGET-len(slots)),
            'candidates': len(rows), 'nontrivial': len(eligible), 'exact_input_duplicates_removed': duplicates,
            'rejections': dict(reasons), 'per_family': dict(Counter(s['family'] for s in slots)), 'cap_per_family': CAP,
            'policy': 'non-trivial only (>=2 steps; beats every one-shot root op and every single catalogue action); round-robin over families',
            'selection_digest': digest_json([s['slot'] for s in slots])}


# ------------------------------------------------------------------- build

def check_case(directory, slot, seconds=240.):
    started = time.monotonic()
    def deadline():
        if time.monotonic()-started >= seconds: raise TimeoutError('case deadline')
    planned = json.loads((Path(directory)/'plans'/f'{slot["slot"]}.json').read_text())
    catalogue = json.loads((ROOT.parents[1]/CATALOGUE).read_text())
    kernel.ws.set_threads(1)
    with kernel.ws.time_limit(seconds):
        item = F.candidate(slot['family'], slot['key']); built = item['build']()
        initial = built['input']
        if kernel.digest(initial) != planned['input_digest']: raise ValueError('construction is not reproducible')
        action_conditions = kernel.conditions(initial, M.BUDGET)
        final = M.replay(initial, action_conditions, planned['steps'])
        if kernel.digest(final) != planned['final_digest']: raise ValueError('replayed endpoint differs from plan')
        check = verify(initial, final, budget=M.BUDGET, samples=8, deadline=deadline)
        guards = list(built['dom'].guards.values())
        if not check.accepted:
            if check.kernel_verdict == 'false' or check.independent == 'failed': raise VerificationError(f'endpoint rejected: {check.reason}')
            independent_check(initial, final, guards, deadline)
            raise ResourceLimit(f'endpoint inconclusive: {check.reason}')
        independent = independent_check(initial, final, guards, deadline)
    keys = {'canonical_key': None, 'renaming_key': None, 'renaming_status': 'not_computed'}
    try:
        with kernel.ws.time_limit(min(20., max(1., seconds-(time.monotonic()-started)))):
            canonical = kernel.canonical_rational(initial); keys['canonical_key'] = kernel.digest(canonical)
            try: keys['renaming_key'] = renaming_fingerprint(canonical, seconds=10.); keys['renaming_status'] = 'computed'
            except ValueError as error: keys['renaming_status'] = 'unsupported_more_than_four_symbols' if 'four' in str(error) else 'unsupported'
    except Exception as error: keys['renaming_status'] = f'unresolved_{type(error).__name__}'
    d = planned['difficulty']
    row = {'schema': VERSION, 'purpose': 'authored_multistep_engineering_only', 'split': 'unassigned', 'training_admitted': False,
           'slot': slot['slot'], 'family': slot['family'], 'key': slot['key'], 'group': F.FAMILIES[slot['family']][0],
           'authoring': {'construction_author': 'assistant', 'method': 'procedural_instance', 'phenomenon': item['phenomenon'],
                         'construction': built['construction'], 'params': item['params'],
                         'strategy_source': planned['teacher'], 'authored_hint': planned['hint'],
                         'reference_claim': 'endpoint of a checked multi-step trace; best found, not a global optimum'},
           'inspiration': {'motifs': inspiration(item['motifs'], catalogue),
                           'note': 'structural inspiration only; no notebook expression copied; notebooks are archive/evaluation-only with licence review pending'},
           'expression_cbor': kernel.encode(initial), 'reference_cbor': kernel.encode(final),
           'digest': kernel.digest(initial), 'reference_digest': kernel.digest(final),
           'conditions': {'construction': _guards(built['dom']), 'action_conditions': action_conditions},
           'trace': planned['steps'],
           'strategy': {'steps': len(planned['steps']), 'uphill_steps': planned['uphill_steps'],
                        'operations': [s['operation'] for s in planned['steps']],
                        'leaf_path': [planned['steps'][0]['leaves_before']]+[s['leaves_after'] for s in planned['steps']]},
           'difficulty': d, 'keys': keys,
           'size': {'input_leaves': d['initial_leaves'], 'reference_leaves': d['final_leaves'],
                    'symbols': len(kernel.symbols(initial))},
           'checks': {'trace_replay': 'passed_python_executor_exact_local_steps', 'exact_kernel': {'status': check.kernel_verdict, 'trust': check.trust},
                      'module_sampler': {'status': check.independent, 'samples': check.samples}, 'independent_endpoint': independent},
           'review': {'human_review': 'pending', 'global_optimality': 'not_claimed'}}
    row['id'] = digest_json(row)
    return row


def validate_row(row, slot):
    document = dict(row); ident = document.pop('id')
    if digest_json(document) != ident: raise ValueError(f'record checksum mismatch: {slot["slot"]}')
    if row['schema'] != VERSION or row['slot'] != slot['slot'] or row['training_admitted'] or row['split'] != 'unassigned':
        raise ValueError(f'record identity or status invalid: {slot["slot"]}')
    if row['checks']['exact_kernel']['status'] != 'true' or row['checks']['independent_endpoint']['status'] != 'passed':
        raise ValueError(f'record lacks passing checks: {slot["slot"]}')
    if row['strategy']['steps'] < MIN_STEPS or not row['difficulty']['beats_one_shot'] or not row['difficulty']['beats_single_action']:
        raise ValueError(f'record is not a non-trivial multi-step example: {slot["slot"]}')
    return row


def _worker(request, timeout, inprocess):
    import subprocess, sys
    if inprocess:
        from .authored_multistep_worker import handle
        return handle(request)
    try:
        run = subprocess.run([sys.executable, '-m', 'wolfsymb_neural.data.authored_multistep_worker'], input=json.dumps(request),
                             capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired: return {'error': 'worker_timeout'}
    if run.returncode: return {'error': f'worker exited {run.returncode}: {run.stderr[-300:]}'}
    return json.loads(run.stdout)


def _quarantined(directory):
    q = Path(directory)/'quarantine'
    return {p.stem for p in q.glob('*.json')} if q.exists() else set()


def build(directory, *, workers=8, seconds=3600, inprocess=False):
    _validate_job(workers, seconds); directory = Path(directory)
    with _exclusive(directory):
        _pin(directory); selection = json.loads((directory/'selection.json').read_text())
        if selection['selection_digest'] != digest_json([s['slot'] for s in selection['slots']]): raise ValueError('selection digest mismatch')
        tasks = []
        for slot in selection['slots']:
            path = directory/'slots'/f'{slot["slot"]}.json'
            if path.exists(): validate_row(json.loads(path.read_text()), slot); continue
            if slot['family'] not in _quarantined(directory): tasks.append({**slot, 'timeout': 270.})
        def run_one(task):
            return _worker({'mode': 'check', 'directory': str(directory), 'slot': {k: task[k] for k in ('slot', 'family', 'key', 'steps')},
                            'seconds': 240.}, task['timeout'], inprocess)
        def on_result(task, result):
            if task['family'] in _quarantined(directory): status = 'skipped_family_quarantined'
            elif 'row' in result: _atomic(directory/'slots'/f'{task["slot"]}.json', validate_row(result['row'], task)); status = 'checked'
            elif result.get('quarantine'):
                _atomic(directory/'quarantine'/f'{task["family"]}.json', {'slot': task['slot'], 'detail': result}); status = 'quarantined'
            else: status = 'unresolved'
            _append(directory/'attempts.jsonl', {'slot': task['slot'], 'family': task['family'], 'status': status, 'error': result.get('error'), 'time': time.time()})
        beat = lambda: _atomic(directory/'checkpoint.json', {'phase': 'checking', 'time': time.time(),
                                                             'checked': len(list((directory/'slots').glob('*.json'))) if (directory/'slots').exists() else 0})
        _pool_loop(tasks, run_one, on_result, workers=workers, seconds=seconds, beat=beat,
                   skip=lambda task: task['family'] in _quarantined(directory))
        return status(directory)


def load_rows(directory):
    directory = Path(directory); selection = json.loads((directory/'selection.json').read_text())
    return [validate_row(json.loads((directory/'slots'/f'{s["slot"]}.json').read_text()), s)
            for s in selection['slots'] if (directory/'slots'/f'{s["slot"]}.json').exists()]


def status(directory):
    directory = Path(directory); selection = json.loads((directory/'selection.json').read_text()); rows = load_rows(directory)
    attempts = [json.loads(l) for l in (directory/'attempts.jsonl').read_text().splitlines()] if (directory/'attempts.jsonl').exists() else []
    last = {a['slot']: a for a in attempts}; checked = {r['slot'] for r in rows}
    return {'schema': 'authored-multistep-summary/1', 'selected': len(selection['slots']), 'checked': len(rows),
            'complete': len(rows) == len(selection['slots']) and not _quarantined(directory),
            'quarantined_families': sorted(_quarantined(directory)),
            'unresolved': sorted(s for s, a in last.items() if s not in checked and a['status'] == 'unresolved'),
            'families': len({r['family'] for r in rows}), 'steps': dict(Counter(r['strategy']['steps'] for r in rows)),
            'training_admitted': 0, 'human_review': 'pending'}


def export(directory, *, partial=False):
    directory = Path(directory)
    with _exclusive(directory):
        if json.loads((directory/'identity.json').read_text()) != json.loads(json.dumps(identity())): raise ValueError('environment differs from recorded identity')
        if _quarantined(directory): raise VerificationError('quarantined family blocks export')
        selection = json.loads((directory/'selection.json').read_text()); rows = load_rows(directory)
        if len(rows) != len(selection['slots']) and not partial: raise ValueError('collection incomplete')
        out = directory/'export'; out.mkdir(exist_ok=True)
        raw = ''.join(canonical_json(r)+'\n' for r in sorted(rows, key=lambda r: r['slot'])).encode()
        with open(out/'authored_multistep_500.jsonl.gz', 'wb') as stream:
            with gzip.GzipFile(fileobj=stream, mode='wb', mtime=0) as gz: gz.write(raw)
        manifest = {'schema': VERSION+'/export', 'records': len(rows), 'selected': len(selection['slots']),
                    'status': 'complete' if len(rows) == len(selection['slots']) else 'incomplete_partial_export',
                    'jsonl_sha256': hashlib.sha256(raw).hexdigest(), 'selection_digest': selection['selection_digest'],
                    'identity_sha256': digest_json(identity()), 'split': 'unassigned', 'training_admitted': 0}
        _atomic(out/'manifest.json', manifest)
        return manifest


def review(directory, output):
    rows = load_rows(directory); by = defaultdict(list)
    for r in rows: by[r['family']].append(r)
    esc = lambda t: t.replace('|', '\\|')
    lines = ['# Review sheet: notebook-inspired multi-step simplification examples', '',
             'Assistant-designed constructions inspired by motifs in 100 arXiv hep-th notebooks (structure only; nothing copied). '
             'Every trace is replayable v2 actions, re-executed exactly; endpoints pass exact kernel equality and eight independent '
             'domain-guarded evaluations. Every example beats every one-shot root operation and every single catalogue action. '
             '**Human review pending**; records are `split="unassigned"`, `training_admitted=false`.', '']
    for family in sorted(by):
        items = sorted(by[family], key=lambda r: r['size']['input_leaves']); first = items[0]
        motifs = '; '.join(sorted({f"{m['arxiv']} {m['motif']}" for r in items for m in r['inspiration']['motifs']}))
        lines += [f'## {family}', '', f'Group `{first["group"]}`. {first["authoring"]["phenomenon"]}', '', f'Inspired by: {motifs}.', '',
                  '| Slot | Leaves path | Steps | Operations | One-shot best | Single-action best | Input (≤120 chars) |', '|---|---|---:|---|---:|---:|---|']
        for r in items:
            text = kernel.text(kernel.decode(r['expression_cbor'])); text = text if len(text) <= 120 else f"({r['size']['input_leaves']} leaves) {r['authoring']['construction']}"
            lines.append(f"| `{r['slot'].split('--')[1]}` | {' → '.join(map(str, r['strategy']['leaf_path']))} | {r['strategy']['steps']} | "
                         f"{', '.join(r['strategy']['operations'])} | {r['difficulty']['best_one_shot_root']} | {r['difficulty']['best_single_action']} | `{esc(text)}` |")
        lines.append('')
    Path(output).write_text('\n'.join(lines)+'\n')
    return len(rows)


def main(argv=None):
    parser = argparse.ArgumentParser(prog='python -m wolfsymb_neural.data.authored_multistep')
    sub_ = parser.add_subparsers(dest='command', required=True)
    for name in ('plan', 'build'):
        p = sub_.add_parser(name); p.add_argument('directory', type=Path); p.add_argument('--workers', type=int, default=8); p.add_argument('--seconds', type=float, default=3600.)
    sub_.add_parser('status').add_argument('directory', type=Path)
    p = sub_.add_parser('export'); p.add_argument('directory', type=Path); p.add_argument('--partial', action='store_true')
    p = sub_.add_parser('review'); p.add_argument('directory', type=Path); p.add_argument('output', type=Path)
    args = parser.parse_args(argv)
    if args.command == 'plan': result = plan(args.directory, workers=args.workers, seconds=args.seconds)
    elif args.command == 'build': result = build(args.directory, workers=args.workers, seconds=args.seconds)
    elif args.command == 'status': result = status(args.directory)
    elif args.command == 'export': result = export(args.directory, partial=args.partial)
    else: result = {'rows': review(args.directory, args.output)}
    print(json.dumps(result, indent=2)[:6000])


if __name__ == '__main__':
    main()
