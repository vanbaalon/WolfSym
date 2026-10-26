"""Prospective ranking of frozen diagnostic models; never trains or promotes.

Reuse screened owned constructors, ancestry isolation and checked sibling
teachers. Cohort and mechanism coverage are pinned before expression access.
Unknown live choices block the local gate instead of becoming invented returns.
"""
from collections import Counter, defaultdict
from pathlib import Path
import argparse
import json
import sqlite3
import time

import numpy as np

from .. import kernel
from ..contracts import Budget
from ..serialization import digest_json, load_json
from . import controller as M, controller_data as D, controller_metrics as CM
from . import fresh_confirmation as E, mechanism_coverage as MC
from . import path_context as X, teacher_lineage as L
from .checkpoint import sha
from .decision_pilot import read_checked
from .failure_coverage import _pin

VERSION = 'frozen-fresh-ranking/1'


def select_waves(rows, index, base, families, partition, *, identity,
                 protected_keys=(), protected_digests=(), waves=2):
    """Repeat the existing metadata-only selector, blocking earlier selections."""
    if type(waves) is not int or not 1 <= waves <= 2:
        raise ValueError('one or two bounded selection waves required')
    keys, digests = set(protected_keys), set(protected_digests)
    selected, shortages = [], []
    for wave in range(waves):
        result = E.select(rows, index, base, families, partition, identity=identity,
                          protected_keys=keys, protected_digests=digests, allow_shortages=True)
        selected.extend(result['cases']); shortages.append(result.get('shortages', {}))
        keys.update(c['renaming'] for c in result['cases'])
        digests.update(c['digest'] for c in result['cases'])
    body = {'schema': VERSION + '/cohort', 'identity': identity, 'cases': selected,
            'shortages_by_wave': shortages, 'maximum_inputs': 48,
            'selection': 'two existing hash-ordered small/large selections per fit group per wave',
            'evaluation_only': True, 'training_admitted': False,
            'solver_outcomes_used': False, 'inner_transfer_expression_access': False,
            'frozen_test_expression_access': False}
    body['id'] = digest_json(body)
    return body


def metadata_plan(module, config):
    """No expression decoding, teacher execution or model inference here."""
    from ..data import owned_staging as S
    refs = config['inputs']; staging = module / refs['staging']['path']
    index = E.staging_index(staging)
    with sqlite3.connect(f'{staging.resolve().as_uri()}?mode=ro', uri=True) as db:
        raw = db.execute("SELECT json_extract(result,'$.row.id'),json_extract(result,'$.row.component'),"
                         "json_extract(result,'$.row.split'),json_extract(result,'$.row.provenance') "
                         "FROM cases WHERE json_extract(result,'$.status')='screened'").fetchall()
    rows = [dict(id=i, component=c, split=s, provenance=json.loads(p)) for i, c, s, p in raw]
    partition = load_json(module / refs['partition']['path'])
    fitting = D._manifest(module / refs['view']['path'])
    if any(c.get('evaluation_only') or c['provenance'].get('evaluation_only') for c in fitting['cases']):
        raise ValueError('fitting source contains evaluation data')
    base = D._manifest(module / refs['historical_dataset']['path'])
    garden = module / config['historical_garden']
    with sqlite3.connect(f'{garden.resolve().as_uri()}?mode=ro', uri=True) as db:
        records = db.execute('SELECT id,provenance,status FROM families ORDER BY id').fetchall()
    if digest_json(records) != config['historical_garden_metadata_sha256']:
        raise ValueError('historical ancestry metadata changed')
    families = {i: dict(provenance=json.loads(p), status=s) for i, p, s in records}
    keys, digests, receipts = S.held_keys([module / p for p in config['protected_corpora']])
    used = {i for g in partition['groups'] for i in g['record_ids']}
    used.update(c['provenance']['source_root_id'] for c in fitting['cases'])
    registry = read_checked(module / refs['registry']['path'])
    used.update(r['row']['provenance']['source_root_id'] for r in registry['views']['deterministic'])
    for name in config['retired_cohorts']:
        for c in load_json(module / refs[name]['path'])['cases']:
            used.add(c['id']); keys.add(c['renaming']); digests.add(c['digest'])
    for c in index.values():
        if c['status'] == 'screened' and c['id'] in used:
            keys.add(c['renaming']); digests.add(c['digest'])
    cohort = select_waves(rows, index, base['cases'], families, partition,
                          identity={'config': digest_json(config), 'protected_receipts': receipts},
                          protected_keys=keys, protected_digests=digests)
    coverage = MC.audit(fitting['cases'], cohort['cases'])
    return cohort, coverage, partition


def choose_panel(context, roles, leaves, limit):
    """Root controls, largest proper factoring targets, then typed diversity."""
    live = context['actions']; chosen = []
    def add(action):
        if action is not None and action not in chosen and len(chosen) < limit:
            chosen.append(action)
    def matching(op, target, inner=''):
        return next((a for a in live if a['operation'] == op and a['target'] == target
                     and a['arguments']['inner_op'] == inner), None)
    for op, inner in (('factor', ''), ('num', 'factor'), ('den', 'factor')):
        add(matching(op, context['source'], inner))
    for role in ('proper_rational', 'proper_polynomial'):
        targets = {a['target'] for a in live if a['operation'] == 'num'
                   and a['arguments']['inner_op'] == 'factor'
                   and roles[a['target']] == role and leaves[a['target']] >= 10}
        if targets:
            target = min(targets, key=lambda t: (-leaves[t], t))
            for op, inner in (('num', 'factor'), ('factor', ''), ('den', 'factor')):
                add(matching(op, target, inner))
    typed = lambda a: (a['operation'], a['arguments']['inner_op'], a['arguments']['coeff_op'], roles[a['target']])
    observed = {typed(a) for a in chosen}
    ordered = sorted(live, key=lambda a: digest_json([VERSION, context['source'], a['id']]))
    for a in ordered:
        if typed(a) not in observed:
            add(a); observed.add(typed(a))
    for a in ordered: add(a)
    return chosen


def evaluation_rows(module, directory, cohort, partition, config, budget, remaining):
    from ..data import owned_staging as S
    from .contrast_coverage import operand_roles
    lineage = L.make(partition['id'], [{'kind': 'deterministic_b2', 'checkpoint': None,
                     'path': VERSION, 'sha256': digest_json(config)}])
    rows = []
    for selected in cohort['cases']:
        path = directory / 'screens' / (selected['id'] + '.json')
        if path.exists():
            rows.append(load_json(path)); continue
        failure = directory / 'screen-failures' / (selected['id'] + '.json')
        if failure.exists(): continue
        if remaining() < 50: return None
        record = S._worker({'descriptor': selected['descriptor'], 'timeout': 40})
        if record['status'] != 'screened':
            # Failure is retained; never replace an input after selection.
            _pin(failure, record)
            continue
        if record['row']['id'] != selected['id'] or any(record[k] != selected[k] for k in
                ('canonical', 'renaming', 'digest', 'leaves', 'stratum')):
            raise ValueError('frozen source isolation metadata changed')
        row = record['row']; expr = kernel.decode(row['expression_cbor'])
        row = {**row, 'evaluation_only': True, 'usage': 'evaluation', 'proposal_profile': 'audit-lazy',
               'provenance': {**row['provenance'], 'source_root_id': row['id'], 'evaluation_only': True,
                              'training_admitted': False, 'teacher_lineage': lineage}}
        context = X.capture(expr, None, row['conditions'], budget, {'fresh_cohort': cohort['id']})
        roles = operand_roles(expr, budget)
        leaves = {kernel.digest(n): kernel.ws.leaf_count(n) for n in kernel.validate(expr, budget)}
        chosen = choose_panel(context, roles, leaves, config['panel_size'])
        row.update(path_context=context, required_panel_actions=chosen, panel_action_limit=config['panel_size'])
        _pin(path, row); rows.append(row)
    return rows


def paired_summary(details, *, samples=4000, minimum_roots=12, minimum_components=4):
    """Primary live-choice comparisons; average seeds within ancestry clusters."""
    if len({r['root'] for r in details}) != len(details):
        raise ValueError('duplicate mathematical root in ranking summary')
    if any(set(r['models']) != {'0', '1', '2'} for r in details):
        raise ValueError('all three frozen model seeds required')
    comparisons = {}
    familiar = [r for r in details if r['seen_mechanism']]
    for baseline in ('constant', 'operation_mean', 'catalogue_order'):
        groups = defaultdict(list); by_seed = defaultdict(list); unknown = 0; total = 0
        roots = set()
        for row in familiar:
            differences = []
            for seed, choice in row['models'].items():
                total += 1; other = row['baselines'][baseline]
                if choice['live_regret'] is None or other['live_regret'] is None:
                    unknown += 1; continue
                delta = other['live_regret'] - choice['live_regret']
                differences.append(delta); by_seed[seed].append(delta)
            if len(differences) == 3:
                groups[row['cluster']].append(float(np.mean(differences))); roots.add(row['root'])
        means = np.array([np.mean(v) for _, v in sorted(groups.items())])
        ci = None
        if len(means):
            boot = np.random.default_rng(25).choice(means, (samples, len(means)), replace=True).mean(axis=1)
            ci = np.quantile(boot, [.025, .975]).tolist()
        support = (ci is not None and ci[0] > 0 and len(roots) >= minimum_roots
                   and len(groups) >= minimum_components and unknown == 0
                   and len(by_seed) == 3 and all(np.mean(v) > 0 for v in by_seed.values()))
        comparisons[baseline] = {'mean_regret_advantage': float(means.mean()) if len(means) else None,
            'component_clustered_95_ci': ci, 'complete_roots': len(roots), 'components': len(groups),
            'paired_seed_choices': total, 'unresolved_paired_choices': unknown,
            'by_seed': {s: float(np.mean(v)) for s, v in by_seed.items()}, 'supported': bool(support)}
    return {'scope': 'fresh instances of trained mechanisms; benefit-head panels, not complete search',
            'comparisons': comparisons, 'passed': all(r['supported'] for r in comparisons.values()),
            'unknown_choices_block_gate': True}


def score(module, directory, config, cohort, coverage, partition):
    from .clean_fit import trivial_scores
    batch, manifest = D.load(directory / 'evaluation', require_clean_teacher=True, allow_evaluation=True)
    held = batch['train']; cases = [c for c in manifest['cases'] if 'tensors' in c]
    fit, fit_manifest = D.load((module / config['inputs']['view']['path']).parent, require_clean_teacher=True)
    means = defaultdict(list)
    for i, c in enumerate(c for c in fit_manifest['cases'] if 'tensors' in c):
        for j, a in enumerate(c['actions']):
            if fit['train']['mask'][i, j]: means[a['operation']].append(float(fit['train']['ns2_benefit'][i, j]))
    priors = {k: float(np.mean(v)) for k, v in means.items()}
    priors['fallback'] = float(np.mean([v for vs in means.values() for v in vs]))
    arrays = {'constant': np.zeros_like(held['mask']), 'operation_mean': trivial_scores(held, cases, priors)}
    order = np.zeros_like(held['mask'])
    for i, c in enumerate(cases):
        positions = {a['id']: j for j, a in enumerate(c['path_context']['actions'])}
        for j, a in enumerate(c['actions']): order[i, j] = -.01 * positions[a['id']]
    arrays['catalogue_order'] = order
    recipe = load_json(module / config['inputs']['recipe']['path'])
    for checkpoint in recipe['checkpoints']:
        path = module / checkpoint['path']
        if sha(path) != checkpoint['sha256']: raise ValueError('fixed checkpoint changed')
        parameters, meta = M.load(path.parent)
        arrays['seed-' + str(checkpoint['seed'])] = M.forward(parameters, held['x'])[:, :, 0]
    ids = [[a['id'] for a in c['actions']] for c in cases]
    metrics = {name: CM.evaluate_scores(values, held, ids, objective='ns2') for name, values in arrays.items()}
    covered = {c['case']: c for c in coverage['cases']}
    clusters = {m: g['canonical_component'] for g in partition['groups'] for m in g['members']}
    details = []
    for i, c in enumerate(cases):
        def choice(name):
            metric = metrics[name]; j = metric['live_choice_indices'][i]
            return {'action': ids[i][j] if j is not None else None,
                    'live_regret': metric['live_choice_regrets'][i],
                    'known_action': bool(j is not None and held['mask'][i, j])}
        details.append({'root': c['id'], 'component': c['component'], 'cluster': clusters[c['component']],
            'stratum': next(r['stratum'] for r in cohort['cases'] if r['id'] == c['id']),
            'seen_mechanism': covered[c['id']]['seen_mechanism_in_component'],
            'mechanism': covered[c['id']]['mechanism']['id'],
            'available_actions': len(c['actions']), 'resolved_actions': int(held['mask'][i].sum()),
            'baselines': {n: choice(n) for n in ('constant', 'operation_mean', 'catalogue_order')},
            'models': {str(s): choice('seed-' + str(s)) for s in (0, 1, 2)}})
    primary = paired_summary(details, minimum_roots=config['minimum_primary_roots'],
                              minimum_components=config['minimum_primary_components'])
    breakdowns = {}
    for field in ('seen_mechanism', 'stratum', 'mechanism', 'component'):
        breakdowns[field] = {}
        for value in sorted({str(r[field]) for r in details}):
            indices = [i for i, r in enumerate(details) if str(r[field]) == value]
            subset = {k: v[indices] for k, v in held.items()}
            breakdowns[field][value] = {name: CM.evaluate_scores(values[indices], subset,
                [ids[i] for i in indices], objective='ns2') for name, values in arrays.items()}
    missing = sorted({c['id'] for c in cohort['cases']} - {c['id'] for c in cases})
    if missing: primary['passed'] = False
    report = {'schema': VERSION, 'identity': load_json(directory / 'identity.json'), 'cohort': cohort['id'],
        'metrics': metrics, 'primary': primary, 'details': details, 'breakdowns': breakdowns,
        'missing_tensor_roots': missing,
        'operation_priors': priors, 'planned_inputs': len(cohort['cases']), 'tensor_panels': len(cases),
        'resolved_actions': int(held['mask'].sum()), 'available_actions': sum(map(len, ids)),
        'training_updates': 0, 'production_promoted': False, 'solver_benefit_tested': False,
        'retired_after_inspection': True, 'evaluation_only': True}
    _pin(directory / 'report.json', report)
    return report


def run(module, directory, config_path, *, seconds=900, prepare=False):
    started = time.monotonic(); kernel.ws.set_threads(1)
    config = load_json(config_path)
    for ref in config['inputs'].values():
        if sha(module / ref['path']) != ref['sha256']: raise ValueError('pinned ranking input changed: ' + ref['path'])
    cohort, coverage, partition = metadata_plan(module, config)
    identity = {'schema': VERSION, 'config': config, 'source_sha256': sha(__file__),
                'teacher_source_sha256': sha(D.__file__), 'selector_source_sha256': sha(E.__file__),
                'metrics_source_sha256': sha(CM.__file__), 'kernel': kernel.provenance()}
    _pin(directory / 'identity.json', identity); _pin(directory / 'cohort.json', cohort)
    _pin(directory / 'coverage.json', coverage)
    print({'planned_inputs': len(cohort['cases']), 'trained_mechanism_inputs': coverage['seen_mechanism_cases'],
           'size_strata': dict(Counter(c['stratum'] for c in cohort['cases'])),
           'shortages': cohort['shortages_by_wave']}, flush=True)
    if prepare: return
    if (directory / 'report.json').exists():
        print({'reused_report': True}, flush=True); return
    remaining = lambda: max(0., min(3600., seconds - (time.monotonic() - started)))
    budget = Budget(**config['teacher_budget'])
    rows_path = directory / 'evaluation-rows.json'
    if not rows_path.exists():
        rows = evaluation_rows(module, directory, cohort, partition, config, budget, remaining)
        if rows is None: return
        _pin(rows_path, rows)
    if remaining() < 50: return
    result = D.prepare(load_json(rows_path), directory / 'evaluation', budget=budget,
                       panel_size=config['panel_size'], maximum=config['maximum_states_per_root'],
                       seconds=remaining(), workers=config['workers'])
    if result.get('status') == 'checkpointed': return
    report = score(module, directory, config, cohort, coverage, partition)
    print({'completed': True, 'primary_passed': report['primary']['passed'],
           'tensor_panels': report['tensor_panels'], 'resolved_actions': report['resolved_actions']}, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, required=True); parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--seconds', type=float, default=900); parser.add_argument('--preflight', action='store_true')
    args = parser.parse_args()
    if not 0 < args.seconds <= 3600: parser.error('one-hour job bound')
    run(Path(__file__).resolve().parents[3], args.output.resolve(), args.config, seconds=args.seconds, prepare=args.preflight)
