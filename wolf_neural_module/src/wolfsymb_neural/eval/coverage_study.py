"""Outcome-independent validation probes; bounded teachers are not optima.

This extends the existing evaluation protocol and Wolfram runner. It neither
admits training data nor reads frozen test expressions.
"""
from dataclasses import asdict, replace
from importlib.resources import files
import json
from pathlib import Path
import sqlite3
import statistics
import time
from urllib.parse import quote

from .. import kernel
from ..check import replay
from ..contracts import Budget
from ..errors import VerificationError
from ..learning.checkpoint import sha
from ..learning.multistep import GuardedChecker
from ..learning.round2 import pin, save
from ..search.native import search
from ..serialization import digest_json, load_json
from .mathematica import suite_identity, summarize_benchmark

VERSION = 'coverage-validation-study/1'


def select(rows, count=200):
    """Round robin over template × size, stable hash within each group."""
    if type(count) is not int or not 1 <= count <= 500:
        raise ValueError('count must be between 1 and 500')
    groups = {}
    seen = set()
    for row in rows:
        if row['split'] != 'validation' or row['id'] in seen:
            raise ValueError('distinct validation inputs required')
        seen.add(row['id'])
        groups.setdefault((row['template'], row['size']['stratum']), []).append(row)
    for group in groups.values():
        group.sort(key=lambda r: digest_json([VERSION, r['id']]))
    ordered = [group[i] for i in range(max(map(len, groups.values()), default=0))
               for _, group in sorted(groups.items()) if i < len(group)]
    if len(ordered) < count:
        raise ValueError('validation shortage')
    return ordered[:count]


def prepare(corpus, directory, count=200):
    corpus, directory = Path(corpus), Path(directory)
    uri = 'file:' + quote(str((corpus / 'corpus.sqlite').resolve())) + '?mode=ro'
    with sqlite3.connect(uri, uri=True) as db:
        # Do not materialize test rows, even for selection or hashing.
        rows = [json.loads(r[0]) for r in db.execute(
            "SELECT row FROM tasks WHERE split='validation' ORDER BY id")]
        source = json.loads(db.execute("SELECT value FROM metadata WHERE key='identity'").fetchone()[0])
    rows = select(rows, count)
    identity = {'schema': VERSION, 'kernel': kernel.provenance(),
                'source_identity_sha256': digest_json(source),
                'selected_rows_sha256': digest_json(rows), 'cases': [r['id'] for r in rows],
                'selection': 'template/stratum round robin, then stable hash; no solver outcomes',
                'source_sha256': sha(Path(__file__)), 'action_caps': [16, 32, 64],
                'time_caps': [.01, .1], 'profiles': ['legacy', 'audit-eager'],
                'probe_budget': asdict(Budget(seconds=.1, catalogue='v2', max_actions=64,
                    max_states=64, max_depth=12, max_candidates=16, max_subsets=16)),
                'teacher_budget': asdict(Budget(seconds=1., catalogue='v2', max_actions=8192,
                    max_states=512, max_depth=6, max_candidates=64, max_subsets=64)),
                'cache_regime': 'fresh session per run; reused process/kernel; not process-cold',
                'held_template_families': len({r['template'] for r in rows}),
                'validation_previously_used': True, 'frozen_test_opened': False,
                'training_admission': False, 'production_promoted': False}
    pin(directory / 'identity.json', identity)
    pin(directory / 'selected.json', rows)
    return rows, identity


def run(corpus, directory, *, count=200, seconds=3500):
    if not 0 < seconds <= 3600:
        raise ValueError('job must be positive and at most one hour')
    started = time.monotonic()
    directory = Path(directory)
    rows, identity = prepare(corpus, directory, count)
    budget = Budget(**identity['probe_budget'])
    observations = []
    for index, row in enumerate(rows):
        source = kernel.decode(row['expression_cbor'])
        if kernel.digest(source) != row['digest']:
            raise VerificationError('corrupt source expression')
        checker = GuardedChecker(source, [kernel.decode(c['expression_cbor'])
            for c in kernel.conditions(source, budget)], budget, point_count=8)
        arms = [(p, t, a, 'b2') for t in identity['time_caps']
                for a in identity['action_caps'] for p in identity['profiles']]
        # Rotate method order before outcomes; the wider teacher always runs last.
        shift = index % len(arms)
        arms = arms[shift:] + arms[:shift] + [('audit-eager', 1., 8192, 'b4')]
        for profile, limit, cap, strategy in arms:
            path = directory / 'cases' / f'{row["id"]}-{profile}-{limit}-{cap}-{strategy}.json'
            if path.exists():
                observations.append(load_json(path))
                continue
            if time.monotonic() - started >= seconds - 10:
                return {'status': 'checkpointed', 'observations': len(observations)}
            session = kernel.ws._core.neural.Session()
            session.search_profile(profile, max_children=512 if strategy == 'b4' else 64)
            b = Budget(**identity['teacher_budget']) if strategy == 'b4' else replace(budget, seconds=limit, max_actions=cap)
            result = search(source, session=session, strategy=strategy, budget=b)
            document = result.to_dict()
            # Outside the measured allowance: verify the complete selected path.
            if replay(document) != result.value:
                raise VerificationError('validation replay differs')
            checker.check(result.value)
            record = {'case': row['id'], 'template': row['template'], 'stratum': row['size']['stratum'],
                      'profile': profile, 'seconds': limit, 'action_cap': cap, 'strategy': strategy,
                      'before': result.complexity_before, 'after': result.complexity_after,
                      'result': document, 'independent_endpoint_points': 8}
            save(path, record)
            observations.append(record)
        print({'validation_cases': index + 1, 'total': len(rows)}, flush=True)
    # One copy of each selected-path artifact; the report is a hash-bound index.
    save(directory / 'report.json', {'identity': identity, 'observation_files': [
        {'path': str(p.relative_to(directory)), 'sha256': sha(p)}
        for p in sorted((directory / 'cases').glob('*.json'))]})
    return summarize(directory)


def read_report(directory):
    directory = Path(directory)
    report = load_json(directory / 'report.json')
    if 'observation_files' in report:
        observations = []
        for item in report['observation_files']:
            path = (directory / item['path']).resolve()
            if not path.is_relative_to((directory / 'cases').resolve()) or sha(path) != item['sha256']:
                raise VerificationError('invalid or corrupt observation artifact')
            observations.append(load_json(path))
        report['observations'] = observations
    return report


def summarize(directory):
    report = read_report(directory)
    grouped = {}
    for row in report['observations']:
        key = (row['profile'], row['seconds'], row['action_cap'], row['strategy'], row['stratum'])
        grouped.setdefault(key, []).append(row)
    groups = []
    for key, rows in sorted(grouped.items()):
        groups.append(dict(zip(('profile', 'seconds', 'action_cap', 'strategy', 'stratum'), key)) |
            {'cases': len(rows), 'median_cost_ratio': statistics.median(r['after'] / r['before'] for r in rows),
             'improved': sum(r['after'] < r['before'] for r in rows),
             'complete': sum(r['result']['search_complete'] for r in rows),
             'overruns': sum(r['result']['stats']['elapsed_seconds'] > r['seconds'] for r in rows),
             'median_actions': statistics.median(r['result']['stats']['actions_attempted'] for r in rows)})
    headroom = []
    for ident in report['identity']['cases']:
        rows = [r for r in report['observations'] if r['case'] == ident]
        teacher = next(r for r in rows if r['strategy'] == 'b4')
        base = next(r for r in rows if r['strategy'] == 'b2' and r['profile'] == 'audit-eager'
                    and r['seconds'] == .1 and r['action_cap'] == 64)
        headroom.append({'case': ident, 'b2': base['after'], 'b4': teacher['after'],
                         'b4_better': teacher['after'] < base['after']})
    return {'identity': report['identity'], 'groups': groups, 'bounded_teacher_headroom': headroom,
            'headroom_cases': sum(r['b4_better'] for r in headroom),
            'limitations': ['six template families; reused validation; no confidence interval or promotion',
                'B4 has wider proposals and larger resources; not an uncapped oracle or a known optimum',
                'session-cold only; measured overruns retained; verification replay excluded from solver timing']}


def prepare_pivot(directory):
    """Reuse the existing safe arithmetic-only Wolfram runner, in small shards."""
    directory = Path(directory)
    report = read_report(directory)
    rows = load_json(directory / 'selected.json')
    for start in range(0, len(rows), 10):
        tasks = []
        for row in rows[start:start + 10]:
            observed = [r for r in report['observations'] if r['case'] == row['id'] and r['seconds'] == .1
                        and r['action_cap'] == 64 and r['strategy'] == 'b2']
            tasks.append({'id': row['id'], 'input_fullform': kernel.fullform(kernel.decode(row['expression_cbor'])),
                          'conditions': kernel.conditions(kernel.decode(row['expression_cbor']), Budget()),
                          'module_outputs': [{'strategy': r['profile'], 'fullform':
                              kernel.fullform(kernel.decode(r['result']['output_cbor']))} for r in observed]})
        suite = {'schema': 'mathematica-suite/1', 'purpose': 'evaluation_only',
                 'dataset_id': digest_json(report['identity']),
                 'config': {'operations': ['Simplify', 'FullSimplify'], 'time_limits': [.1],
                            'cache_modes': ['cold'], 'memory_limit_mb': 512, 'verification_seconds': 5},
                 'tasks': tasks}
        suite['suite_id'] = suite_identity(suite)
        target = directory / 'pivot' / str(start // 10)
        pin(target / 'suite.json', suite)
        runner = files('wolfsymb_neural.eval').joinpath('runner.wl').read_text()
        if (target / 'runner.wl').exists() and (target / 'runner.wl').read_text() != runner:
            raise ValueError('pinned Wolfram runner changed')
        (target / 'runner.wl').write_text(runner)
    return {'shards': (len(rows) + 9) // 10, 'tasks': len(rows), 'time_limit': .1,
            'cache': 'ClearSystemCache before each operation; reused private kernel'}


def summarize_pivot(directory):
    directory = Path(directory)
    identity = load_json(directory / 'identity.json')
    groups, cases, artifacts = {}, [], []
    checked = 0
    for start in range(0, len(identity['cases']), 10):
        target = directory / 'pivot' / str(start // 10)
        suite = load_json(target / 'suite.json')
        cases.extend(t['id'] for t in suite['tasks'])
        summary = summarize_benchmark(target / 'suite.json', target / 'mathematica.json',
            module_strategies=('legacy', 'audit-eager'), baseline_strategy='audit-eager')
        checked += summary['module_checks']
        for group in summary['groups']:
            total = groups.setdefault(group['operation'], {'operation': group['operation']})
            for key in ('completed', 'timeouts', 'other_failures', 'b2_quality_win', 'tie', 'b2_quality_loss'):
                total[key] = total.get(key, 0) + group[key]
        artifacts.append({'directory': str(target.relative_to(directory)),
                          'suite_sha256': sha(target / 'suite.json'),
                          'report_sha256': sha(target / 'mathematica.json')})
    if cases != identity['cases']:
        raise VerificationError('pivot case selection differs from the frozen validation list')
    return {'cases': len(cases), 'module_checks': checked, 'groups': list(groups.values()),
            'artifacts': artifacts, 'time_limit': .1, 'wolfram_version': summary['wolfram_version'],
            'all_returned_results_checked': True, 'frozen_test_opened': False,
            'pivot_decision': 'No evidence for scalar saturation; full NS-2 pivot decision remains open.',
            'limitations': ['200 reused validation inputs from six templates; no headline generalization interval',
                'cache-cold private live kernel, not fresh-process timing',
                'only the 0.1-second point; reference timeouts are unresolved, not B2 wins',
                'reference allowance excludes output checking; native allowance includes endpoint checking',
                'no equal-total-wall-time speedup claim; wider cold-cache budget grid remains pending']}
