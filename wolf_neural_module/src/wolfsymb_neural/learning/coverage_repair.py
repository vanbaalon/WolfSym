"""One bounded fitting-only coverage repair after round 25; no evaluation run.

Reuse owned fitting roots, checked stored prefixes, the frozen panel nominator,
sibling teachers and training recipe. No fresh expressions or outcomes enter
selection, labels or optimization. Unknown returns stay masked in both arms.
"""
from collections import Counter, defaultdict
from dataclasses import replace
from pathlib import Path
import argparse
import time

import numpy as np

from .. import kernel
from ..contracts import Budget
from ..serialization import digest_json, load_json
from . import controller as M, controller_data as D, controller_training as T
from . import clean_fit as F, fresh_ranking as R, fresh_confirmation as E
from . import inner_partition as P, teacher_lineage as L, path_context as X
from .checkpoint import sha, read_tensors, write_tensors
from .failure_coverage import _pin
from .search_diagnostics import GraphArchive

VERSION = 'bounded-fitting-coverage-repair/1'


def repair_panel(context, roles, leaves, limit):
    """Preserve factoring controls; reserve free slots for named sparse actions."""
    base = R.choose_panel(context, roles, leaves, limit)
    controls = [a for a in base if a['operation'] == 'factor' or
                a['operation'] in ('num', 'den') and a['arguments']['inner_op'] == 'factor']
    chosen = controls[:max(0, limit - 3)]
    for operation, role in (('horner', 'root'), ('horner', 'proper'), ('together', 'proper')):
        available = [a for a in context['actions'] if a['operation'] == operation
                     and ('root' if a['source'] == a['target'] else 'proper') == role]
        if available and len(chosen) < limit:
            candidate = min(available, key=lambda a: (-leaves[a['target']], a['id']))
            if candidate not in chosen: chosen.append(candidate)
    for a in base:
        if len(chosen) < limit and a not in chosen: chosen.append(a)
    return chosen


def select_sources(cases, index, partition, blocked_roots, maximum=12):
    """Whole fitting groups round robin, then hashed roots/prefixes; no returns."""
    if type(maximum) is not int or not 1 <= maximum <= 12:
        raise ValueError('at most twelve fitting roots')
    bins = defaultdict(dict)
    for c in cases:
        root = c['provenance']['source_root_id']
        if (P.role(c, partition) != 'fit' or c['provenance'].get('evaluation_only')
                or root in blocked_roots):
            raise ValueError('reserved or retired case in fitting source')
        old = index.get(root)
        if (old is None or old['status'] != 'screened' or old['descriptor']['split'] != 'train'
                or old['descriptor'] != c['provenance']['descriptor']):
            raise ValueError('fitting root descriptor differs from screened source')
        bins[c['component']].setdefault(root, []).append(c)
    selected = []; used = set()
    while len(selected) < maximum:
        changed = False
        for component, roots in sorted(bins.items()):
            available = [r for r in roots if r not in used]
            if not available: continue
            root = min(available, key=lambda r: digest_json([VERSION, r])); used.add(root)
            original = min(roots[root], key=lambda c: c['id'])
            prefixes = [c for c in roots[root] if 'root' in c
                        and c['path_context']['source'] != index[root]['digest']]
            prefix = min(prefixes, key=lambda c: digest_json([VERSION, c['id']])) if prefixes else None
            selected.append({'root': root, 'component': component, 'descriptor': index[root]['descriptor'],
                'exemplar': original['id'], 'prefix': prefix['id'] if prefix else None,
                'isolation': {k: index[root][k] for k in ('canonical', 'renaming', 'digest', 'leaves')}})
            changed = True
            if len(selected) == maximum: break
        if not changed: break
    return selected


def prepare_rows(module, directory, selected, manifest, partition, config, remaining):
    from ..data import owned_staging as S
    from .contrast_coverage import operand_roles
    cases = {c['id']: c for c in manifest['cases']}; budget = Budget(**config['teacher_budget'])
    rows = []
    for item in selected:
        for kind in ('root', 'prefix'):
            if kind == 'prefix' and item['prefix'] is None: continue
            path = directory / 'rows' / (item['root'] + '-' + kind + '.json')
            failure = directory / 'row-failures' / (item['root'] + '-' + kind + '.json')
            if path.exists(): rows.append(load_json(path)); continue
            if failure.exists(): continue
            if remaining() < 50: return None
            case = cases[item['exemplar'] if kind == 'root' else item['prefix']]
            if kind == 'root':
                screened = S._worker({'descriptor': item['descriptor'], 'timeout': 40})
                if screened['status'] != 'screened':
                    _pin(failure, screened); continue
                if screened['row']['id'] != item['root'] or any(screened[k] != v for k, v in item['isolation'].items()):
                    raise ValueError('fitting source isolation changed')
                expr = kernel.decode(screened['row']['expression_cbor']); guards = screened['row']['conditions']
                local = budget
            else:
                source = Path(case['artifact_directory'])
                stored = D._manifest(source / 'dataset.json')
                garden = Path(case.get('graph_directory') or stored.get('garden_directory', source / 'garden'))
                with GraphArchive(garden) as archive:
                    expr, guards, _ = archive.node(case['root'])
                if kernel.digest(expr) != case['path_context']['source']:
                    raise ValueError('stored prefix source differs')
                local = replace(budget, max_depth=min(budget.max_depth, case['path_context']['remaining_depth']),
                                max_actions=min(budget.max_actions, case['path_context']['remaining_actions']))
            original = dict(case['provenance'])
            if kind == 'root':
                # Regeneration is the original constructor, not its archived
                # descendant. Do not attach a prefix ending at a different state.
                keep = ('source', 'constructor_version', 'descriptor', 'external_expression_used',
                        'source_root_id', 'candidate_context_parent', 'ancestry_admission',
                        'ancestry_anchor_relation', 'training_admitted', 'teacher_lineage',
                        'mechanism_class', 'inner_partition')
                original = {k: v for k, v in original.items() if k in keep}
                original.update(student_segments=[], prefix_index=0)
            provenance = {**original, 'repair_source_case': case['id'],
                'repair_origin': kind, 'repair_version': VERSION, 'new_independent_ancestry': False,
                'scope': 'local checked source decision with declared remaining depth/actions; not a resumed timed root run'}
            L.validate(provenance['teacher_lineage'], require_clean=True)
            context = X.capture(expr, None, guards, local, {'repair_root': item['root'], 'origin': kind})
            roles = operand_roles(expr, local)
            leaves = {kernel.digest(n): kernel.ws.leaf_count(n) for n in kernel.validate(expr, local)}
            panel = repair_panel(context, roles, leaves, config['panel_size'])
            row = {'id': digest_json([VERSION, item['root'], context['source'], context['domain']]),
                'component': item['component'], 'split': 'train', 'expression_cbor': kernel.encode(expr),
                'conditions': guards, 'path_context': context, 'proposal_profile': 'audit-lazy',
                'required_panel_actions': panel, 'panel_action_limit': config['panel_size'], 'provenance': provenance}
            if P.role(row, partition) != 'fit': raise ValueError('reconstructed row crossed ancestry')
            _pin(path, row); rows.append(row)
    # Multiple representations of one decision do not create extra examples.
    unique = {r['id']: r for r in rows}
    return list(unique.values())


def coverage(batch, cases, config):
    counts = Counter(); components = set(); resolved_panels = 0; other = 0
    for i, c in enumerate(cases):
        if batch['mask'][i].any(): components.add(c['component']); resolved_panels += 1
        for j, a in enumerate(c['actions']):
            if not batch['mask'][i, j]: continue
            key = (a['operation'], a['arguments']['inner_op'], 'root' if a['source'] == a['target'] else 'proper')
            counts[key] += 1
            if a['operation'] != 'factor' and not (a['operation'] in ('num', 'den') and a['arguments']['inner_op'] == 'factor'):
                other += 1
    repeated = sum(n >= 2 for (op, inner, _), n in counts.items()
                   if op != 'factor' and not (op in ('num', 'den') and inner == 'factor'))
    passed = (resolved_panels >= config['minimum_resolved_panels']
              and len(components) >= config['minimum_components']
              and other >= config['minimum_nonfactoring_returns']
              and repeated >= config['minimum_repeated_nonfactoring_signatures'])
    return {'resolved_panels': resolved_panels, 'resolved_components': len(components),
        'resolved_returns': int(batch['mask'].sum()), 'nonfactoring_returns': other,
        'repeated_nonfactoring_signatures': repeated,
        'counts': [{'operation': k[0], 'inner': k[1], 'target': k[2], 'count': v} for k, v in sorted(counts.items())],
        'passed': passed, 'unknowns_remain_masked': True}


def fitting_view(base, new, output, partition, hidden):
    cases = []; sources = []
    for directory, is_new in ((base, False), (new, True)):
        manifest = D._manifest(directory / 'dataset.json'); sources.append(manifest['id'])
        for original in manifest['cases']:
            if P.role(original, partition) != 'fit' or original['provenance'].get('evaluation_only'):
                raise ValueError('reserved source in repair view')
            case = {**original, 'artifact_directory': str(Path(original.get('artifact_directory', directory)).resolve())}
            if is_new and hidden and 'tensors' in case:
                path = Path(case['artifact_directory']) / 'cases' / (case['id'] + '.safetensors')
                if sha(path) != case['tensors']['sha256']: raise ValueError('repair tensor changed')
                arrays = read_tensors(path, case['tensors']['shapes'])
                for key in ('mask', 'benefit', 'steps', 'ns2_benefit'): arrays[key].fill(0)
                case['masked_source_case'] = case['id']; case['id'] = digest_json([VERSION, 'hidden', case['id']])
                case['artifact_directory'] = str(output.resolve())
                target = output / 'cases' / (case['id'] + '.safetensors'); write_tensors(target, arrays)
                case['tensors'] = {'sha256': sha(target), 'shapes': {k: list(v.shape) for k, v in arrays.items()}}
            cases.append(case)
    result = {'schema': D.VERSION, 'identity': {'features': 'arithmetic-relations/5',
              'budget': {'catalogue': 'v3'}, 'sources': sources, 'new_labels_hidden': hidden},
              'cases': cases, 'inner_partition': partition['id'],
              'usage': 'fitting-only bounded repair; no evaluation admission'}
    result['id'] = digest_json(result); _pin(output / 'dataset.json', result)
    D.load(output, require_clean_teacher=True)
    return result


def fit_gate(fits, config):
    if len(fits) != 6 or {(f['arm'], f['seed']) for f in fits} != {(a, s) for a in ('hidden', 'visible') for s in (0, 1, 2)}:
        raise ValueError('six matched final fits required')
    pairs = {s: {a: next(f for f in fits if f['arm'] == a and f['seed'] == s)
                 for a in ('hidden', 'visible')} for s in (0, 1, 2)}
    adequate = all(p['visible']['new']['mean_best_known_regret'] <= config['maximum_new_regret'] for p in pairs.values())
    retention = all(p['visible']['old']['mean_best_known_regret'] <= min(p['hidden']['old']['mean_best_known_regret'],
                    p['visible']['parent_old']['mean_best_known_regret']) + config['retention_allowance'] for p in pairs.values())
    matched = all(p['hidden']['steps'] == p['visible']['steps'] and p['hidden']['rng'] == p['visible']['rng'] for p in pairs.values())
    return {'all_seed_new_fitting_adequate': adequate, 'old_fitting_retention': retention,
            'matched_work_and_sampler_rng': matched, 'passed': adequate and retention and matched}


def matched_views(hidden, visible, old_count):
    np.testing.assert_array_equal(hidden['x'], visible['x'])
    # New timing-censored witnesses are new supervision too. Only inherited
    # floors must match; the control intentionally hides every new return.
    for key in ('witness_floor_mask', 'witness_ns2_benefit', 'mask', 'ns2_benefit'):
        np.testing.assert_array_equal(hidden[key][:old_count], visible[key][:old_count])


def pin_execution(directory, identity, amendment_path=None):
    path = directory / 'identity.json'
    if not path.exists() or load_json(path) == identity:
        _pin(path, identity); return
    if amendment_path is None: raise ValueError('repair execution changed; explicit pinned source amendment required')
    previous = load_json(path); amendment = load_json(amendment_path)
    if (amendment['previous_identity_sha256'] != sha(path)
            or amendment['old_source_sha256'] != previous['source_sha256']
            or amendment['new_source_sha256'] != identity['source_sha256']
            or {**previous, 'source_sha256': identity['source_sha256']} != identity):
        raise ValueError('amendment cannot change data, protocol, teacher or trainer')
    for ref in [*amendment['completed_controls'], amendment['frozen_teacher']]:
        if sha(directory / ref['path']) != ref['sha256']: raise ValueError('completed control or teacher changed')
    _pin(directory / 'execution-amendment.json', amendment)


def train(module, directory, config, partition, new_batch, new_cases, remaining):
    base = (module / config['inputs']['view']['path']).parent
    old_batch, old_meta = D.load(base, require_clean_teacher=True)
    if set(old_batch) != {'train'}: raise ValueError('repair must have no held split')
    old_cases = [c for c in old_meta['cases'] if 'tensors' in c]
    recipe = load_json(module / config['inputs']['recipe']['path'])
    data = {}; fits = []
    for arm in ('hidden', 'visible'):
        view = directory / 'views' / arm
        fitting_view(base, directory / 'teachers', view, partition, arm == 'hidden')
        data[arm], _ = D.load(view, require_clean_teacher=True)
        if arm == 'visible':
            matched_views(data['hidden']['train'], data['visible']['train'], len(old_cases))
        for seed in (0, 1, 2):
            if remaining() < 35: return None
            path = directory / arm / f'seed-{seed}'
            result = T.train(view, path, seed=seed, width=0, epochs=20, batch_size=8, seconds=remaining(),
                sampler='uniform', mode='pairwise', objective='ns2', semantic_weight=0,
                conditional=True, diagnostic=True, require_clean_teacher=True, benefit_only=True,
                witness_floor_weight=1, benefit_initialization='zero')
            if result.get('status') == 'checkpointed': return None
            weights, checkpoint = M.load(path); initial = T.initial_parameters(seed, 0, True, 'v3', 'zero')
            for key, value in weights.items():
                frozen = np.ones_like(value, dtype=bool)
                if key in ('input.w', 'input.b'): frozen[..., 0] = False
                if key.startswith('policy.'): frozen.fill(False)
                np.testing.assert_array_equal(value[frozen], initial[key][frozen])
            try: M.ControllerPolicy(path)
            except ValueError as error:
                if 'diagnostic fitting' not in str(error): raise
            else: raise ValueError('diagnostic checkpoint admitted to search')
            parent_ref = next(c for c in recipe['checkpoints'] if c['seed'] == seed)
            parent_path = module / parent_ref['path']
            if sha(parent_path) != parent_ref['sha256']: raise ValueError('frozen parent changed')
            parent, _ = M.load(parent_path.parent)
            fits.append({'arm': arm, 'seed': seed, 'path': str(path.relative_to(directory)),
                'checkpoint_sha256': sha(path / 'checkpoint.json'), 'steps': checkpoint['training']['step'],
                'rng': checkpoint['training']['rng'], 'frozen_heads_unchanged': True, 'search_use_rejected': True,
                'new': F.evaluate(weights, new_batch, new_cases),
                'old': F.evaluate(weights, old_batch['train'], old_cases),
                'parent_old': F.evaluate(parent, old_batch['train'], old_cases)})
            print({'arm': arm, 'seed': seed, 'steps': fits[-1]['steps'],
                   'new_regret': fits[-1]['new']['mean_best_known_regret'],
                   'old_regret': fits[-1]['old']['mean_best_known_regret']}, flush=True)
    return fits


def run(module, directory, config_path, seconds=900, prepare=False, amendment_path=None):
    started = time.monotonic(); kernel.ws.set_threads(1); config = load_json(config_path)
    for ref in config['inputs'].values():
        if sha(module / ref['path']) != ref['sha256']: raise ValueError('repair input changed: ' + ref['path'])
    partition = load_json(module / config['inputs']['partition']['path'])
    manifest = D._manifest(module / config['inputs']['view']['path'])
    index = {c['id']: c for c in E.staging_index(module / config['inputs']['staging']['path']).values() if c['status'] == 'screened'}
    blocked = set(); protected = {k: set() for k in ('canonical', 'renaming', 'digest')}
    for name in config['retired_cohorts']:
        for c in load_json(module / config['inputs'][name]['path'])['cases']:
            blocked.add(c['id'])
            for key in protected: protected[key].add(c[key])
    selected = select_sources(manifest['cases'], index, partition, blocked)
    if any(v in protected[k] for c in selected for k, v in c['isolation'].items() if k in protected):
        raise ValueError('repair root is equivalent to retired evaluation input')
    if len({c['component'] for c in selected}) < config['minimum_components']:
        raise ValueError('insufficient fitting ancestry; do not expand the repair')
    identity = {'schema': VERSION, 'config': config, 'source_sha256': sha(__file__),
                'teacher_sha256': sha(D.__file__), 'trainer_sha256': sha(T.__file__),
                'panel_sha256': sha(R.__file__), 'kernel': kernel.provenance()}
    pin_execution(directory, identity, amendment_path); _pin(directory / 'selection.json', selected)
    remaining = lambda: max(0., min(3600., seconds - (time.monotonic() - started)))
    if (directory / 'report.json').exists():
        report = load_json(directory / 'report.json')
        for fit in report['fits']:
            if sha(directory / fit['path'] / 'checkpoint.json') != fit['checkpoint_sha256']: raise ValueError('completed fit changed')
        print({'reused_report': True}, flush=True); return
    rows_path = directory / 'teacher-rows.json'
    if not rows_path.exists():
        rows = prepare_rows(module, directory, selected, manifest, partition, config, remaining)
        if rows is None: return
        _pin(rows_path, rows)
    rows = load_json(rows_path)
    print({'roots': len(selected), 'components': len({c['component'] for c in selected}),
           'panels': len(rows), 'proposed_actions': sum(len(r['required_panel_actions']) for r in rows)}, flush=True)
    if prepare: return
    if remaining() < 50: return
    teacher_manifest = directory / 'teachers/dataset.json'
    if teacher_manifest.exists():
        # Preserve the completed timed observations and their manifest identity.
        result = D._manifest(teacher_manifest)
        if (result['identity'] != load_json(directory / 'teachers/identity.json')
                or result['identity']['inputs'] != digest_json(rows)
                or result['identity']['source_sha256'] != sha(D.__file__)):
            raise ValueError('completed teacher inputs or implementation changed')
    else:
        result = D.prepare(rows, directory / 'teachers', budget=Budget(**config['teacher_budget']),
            panel_size=config['panel_size'], maximum=config['maximum_states_per_panel'],
            workers=config['workers'], seconds=remaining())
    if result.get('status') == 'checkpointed': return
    batch, teachers = D.load(directory / 'teachers', require_clean_teacher=True)
    new = batch['train']; new_cases = [c for c in teachers['cases'] if 'tensors' in c]
    evidence = coverage(new, new_cases, config); _pin(directory / 'coverage.json', evidence)
    print({'coverage': evidence}, flush=True)
    fits = []
    if evidence['passed']:
        fits = train(module, directory, config, partition, new, new_cases, remaining)
        if fits is None: return
    gate = fit_gate(fits, config) if fits else {'passed': False, 'reason': 'checked action coverage shortage; no training'}
    _pin(directory / 'report.json', {'identity': identity, 'coverage': evidence, 'fits': fits, 'gate': gate,
         'evaluation_expressions_opened': False, 'production_promoted': False,
         'scope': 'one bounded fitting-only coverage repair; final models and all seeds'})
    print({'completed': True, 'gate': gate}, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, required=True); parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--seconds', type=float, default=900); parser.add_argument('--preflight', action='store_true')
    parser.add_argument('--source-amendment', type=Path)
    args = parser.parse_args()
    if not 0 < args.seconds <= 3600: parser.error('one-hour job bound')
    run(Path(__file__).resolve().parents[3], args.output.resolve(), args.config, args.seconds,
        args.preflight, args.source_amendment)
