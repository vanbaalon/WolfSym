"""Fit-only failure-directed route bounds and unguided sibling contrasts.

The confirmation inputs stay evaluation-only. Mathematical witnesses, bounded
sibling observations and timing-selected plateau routes retain separate roles.
"""
from collections import Counter, defaultdict
from contextlib import ExitStack
from dataclasses import replace
from pathlib import Path
import time

from .. import kernel
from ..contracts import Budget
from ..errors import ResourceLimit, VerificationError
from ..serialization import digest_json, load_json
from . import controller_data as D, inner_partition as P, route_bounds as R, plateau_bridges as B
from .checkpoint import sha, write_tensors
from .deadline import DeadlineSolver
from .decision_pilot import read_checked, write_checked
from .failure_coverage import _pin
from .fresh_confirmation import staging_index, qualify_result
from .performance import save
from .search_diagnostics import GraphArchive

VERSION = 'failure-directed-fit-routes/1'
FAILURES = {'legacy/bayes_net_posterior': 'hmm_forward',
            'legacy/cayley_bezout_quotient': 'linear_elimination',
            'legacy/partition_function_moments': 'partition_function_moments'}


def teacher_solvers(checkpoint):
    """Validate request-worker contracts during preflight, without starting one."""
    return {arm: DeadlineSolver(checkpoint if arm == 'policy' else None,
        profile='audit-lazy', max_children=512, reserve_every=4 if arm == 'policy' else 0,
        trace_events=30000 if arm == 'b2' else 0,
        trace_bytes=(16 << 20) if arm == 'b2' else 0, reuse_admission=True)
        for arm in ('b2', 'policy')}


def select(cases, partition, costs, index, confirmation, *, exclude=()):
    """Two per fit ancestry, plus one for each named failure recipe; input only."""
    P.validate(partition)
    protected = {k: {r[k] for r in confirmation['cases']} for k in ('canonical', 'renaming', 'digest')}
    excluded = set(exclude) | {r['id'] for r in confirmation['cases']}
    groups = defaultdict(list)
    for row in cases:
        p = row['provenance']
        if row['split'] != 'train' or p.get('source') != 'original_constructor': continue
        if P.role(row, partition) != 'fit' or row['id'] in excluded: continue
        if p.get('student_segments') or p.get('student_trace'): continue
        recipe = p['descriptor']['family']; component = row['component']
        if component in FAILURES and recipe != FAILURES[component]: continue
        before = costs[row['root']]
        if not 100 <= before <= 10000: continue
        old = index.get(digest_json(p['descriptor']))
        if old is None or old['status'] != 'screened': raise ValueError('unresolved sibling isolation')
        if any(old[k] in protected[k] for k in protected): continue
        groups[component].append({'id': row['id'], 'root': row['root'], 'component': component,
            'before': before, 'recipe': recipe, 'keys': {k: old[k] for k in protected}})
    expected = {m for g in partition['groups'] if g['inner_split'] == 'fit' for m in g['members']}
    if set(groups) != expected: raise ValueError('missing targeted fit group')
    selected = []; seen = {k: set(v) for k, v in protected.items()}
    for component, items in sorted(groups.items()):
        for slot in range(3 if component in FAILURES else 2):
            eligible = [r for r in items if all(r['keys'][k] not in seen[k] for k in seen)]
            if not eligible: raise ValueError('insufficient distinct fit siblings: '+component)
            winner = min(eligible, key=lambda r: ((-r['before'] if slot == 1 else abs(r['before']-(200 if slot == 0 else 500))),
                                                  digest_json([VERSION, r['id']])))
            selected.append(winner)
            for k in seen: seen[k].add(winner['keys'][k])
    return selected


def run(module, directory, config_path, *, seconds=900, prepare=False):
    module, directory = Path(module), Path(directory)
    config = load_json(config_path)
    for item in config['inputs'].values():
        if sha(module/item['path']) != item['sha256']: raise ValueError('targeted input changed: '+item['path'])
    if kernel.ws._core.neural.version() != config['native_version']: raise ValueError('targeted runtime differs')
    partition = load_json(module/config['inputs']['partition']['path'])
    base = D._manifest(module/config['inputs']['dataset']['path'])
    confirmation = load_json(module/config['inputs']['confirmation']['path'])
    with GraphArchive(base['garden_directory']) as archive:
        costs = dict(archive.db.execute('SELECT id,cost FROM nodes'))
    chosen = select(base['cases'], partition, costs, staging_index(module/config['inputs']['staging']['path']),
                    confirmation, exclude=config['exclude_roots'])
    if chosen != config['roots']: raise ValueError('post-outcome targeted root selection changed')
    configured_solvers = teacher_solvers(module/config['checkpoint'])
    identity = {'schema': VERSION, 'config': config, 'kernel': kernel.provenance(),
        'sources': {p.name: sha(p) for p in (Path(__file__), Path(D.__file__), Path(R.__file__), Path(B.__file__))}}
    _pin(directory/'identity.json', identity); _pin(directory/'selection.json', chosen)
    if prepare:
        print({'roots': len(chosen), 'groups': len({r['component'] for r in chosen})}, flush=True); return
    if (directory/'QUARANTINED.json').exists(): raise VerificationError('quarantine blocks targeted shard')
    started = time.monotonic(); kernel.ws.set_threads(1)
    by_id = {r['id']: r for r in base['cases']}; records = []; cases = []; anchors = []; bridges = []
    long_budget = Budget(**config['teacher_budget']); audit_budget = replace(long_budget, seconds=30)
    with GraphArchive(base['garden_directory']) as archive, ExitStack() as stack:
        solvers = {arm: stack.enter_context(solver) for arm,solver in configured_solvers.items()}
        for source in chosen:
            if seconds-(time.monotonic()-started) < 85:
                save(directory/'progress.json', {'status': 'checkpointed', 'roots': len(records)}); return
            row = by_id[source['id']]
            if P.role(row, partition) != 'fit': raise ValueError('targeted teacher crossed inner partition')
            expr, guards, _ = archive.node(row['root'])
            if kernel.ws.leaf_count(expr) != source['before'] or kernel.digest(expr) != source['keys']['digest']:
                raise VerificationError('targeted source cost/isolation key differs')
            row = {**{k: row[k] for k in ('id', 'component', 'split', 'provenance')},
                'expression_cbor': kernel.encode(expr), 'conditions': guards, 'proposal_profile': 'audit-lazy'}
            _pin(directory/'sources'/(row['id']+'.json'), row)
            candidates = []; evidence = []; envelopes = {}
            for arm in ('b2', 'policy'):
                path = directory/'observations'/(row['id']+'-'+arm+'.json.gz')
                attempt = directory/'attempts'/path.name
                budget = long_budget if arm == 'b2' else replace(long_budget, seconds=config['policy_seconds'])
                if path.exists(): envelope = read_checked(path)['envelope']
                elif attempt.exists():
                    evidence.append({'arm': arm, 'status': 'lost_observation_no_restart'}); continue
                else:
                    write_checked(attempt, {'source': row['id'], 'arm': arm, 'budget': vars(budget)})
                    envelope = solvers[arm].solve_resident(expr, budget=budget)
                    write_checked(path, {'envelope': envelope})
                doc = envelope['result']; qualify_result(doc); envelopes[arm] = envelope
                evidence.append({'arm': arm, 'path': str(path.relative_to(directory)), 'sha256': sha(path),
                    'after': doc['complexity_after'], 'steps': len(doc['trace'])})
                if doc['source_digest'] != kernel.digest(expr) or doc['budget'] != vars(budget):
                    raise VerificationError('targeted request/source differs')
                if doc['trace'] and doc['complexity_after'] < source['before']:
                    candidates.append({'id': digest_json([row['id'], arm, doc['trace']]), 'origin_kind': 'live_search',
                        'source': doc['source_digest'], 'before': source['before'], 'after': doc['complexity_after'],
                        'trace': doc['trace'], 'evidence': evidence[-1]})
            checkpoint = directory/'admissions'/(row['id']+'.json.gz')
            if checkpoint.exists(): result = read_checked(checkpoint)['result']
            else:
                proofs = []; statuses = []; cache = {}; case = None
                try:
                    with kernel.ws.time_limit(30):
                        for item in R.select_routes(candidates):
                            admitted = R.admit(row, item['route'], partition, audit_budget, cache)
                            statuses.append({k: v for k, v in admitted.items() if k != 'proof'})
                            if admitted['status'] == 'checked': proofs.append(admitted['proof'])
                        if proofs:
                            arrays, case = R.pack_panel(row, proofs, partition, audit_budget, panel_size=12)
                            case['route_proofs'] = []
                            for proof in proofs:
                                path = directory/'routes'/(proof['id']+'.json.gz'); write_checked(path, {'proof': proof})
                                case['route_proofs'].append({'id': proof['id'], 'sha256': sha(path)})
                            R.validate_case(case, directory, arrays)
                            path = directory/'cases'/(case['id']+'.safetensors'); write_tensors(path, arrays)
                            case['tensors'] = {'sha256': sha(path), 'shapes': {k: list(v.shape) for k, v in arrays.items()}}
                    result = {'source': row['id'], 'component': row['component'], 'case': case,
                        'proofs': proofs, 'statuses': statuses, 'evidence': evidence, 'status': 'checked'}
                except (ResourceLimit, kernel.ws.errors.TimeBudgetExceeded, *kernel.operation_error_types()) as error:
                    result = {'source': row['id'], 'component': row['component'], 'case': None,
                        'proofs': [], 'status': 'censored', 'reason': str(error), 'evidence': evidence}
                except VerificationError as error:
                    if 'inconclusive' in str(error):
                        result = {'source': row['id'], 'component': row['component'], 'case': None,
                            'proofs': [], 'status': 'inconclusive', 'reason': str(error), 'evidence': evidence}
                    else:
                        save(directory/'QUARANTINED.json', {'source': row['id'], 'reason': str(error)}); raise
                write_checked(checkpoint, {'result': result, 'evidence': evidence})
            if read_checked(checkpoint)['evidence'] != evidence: raise ValueError('targeted admission resume differs')
            if result['case']: cases.append(result['case'])
            required = {p['first_action']: p['trace'][0]['action'] for p in result['proofs']}
            anchor_id = digest_json([VERSION, 'contrast', row['id'], config['anchor_budget'], sorted(required)])
            anchors.append({**row, 'id': anchor_id,
                'provenance': {**row['provenance'], 'source_root_id': row['id'],
                    'contrast_source_case': row['id'], 'inner_partition': partition['id']},
                'required_panel_actions': [required[k] for k in sorted(required)], 'panel_action_limit': 3})
            if P.role(anchors[-1], partition) != 'fit': raise ValueError('contrast parent crossed partition')
            plateau_path = directory/'plateaus'/(row['id']+'.json.gz')
            if plateau_path.exists(): plateau = read_checked(plateau_path)['result']
            else:
                try:
                    if 'b2' in envelopes and envelopes['b2']['result']['stats'].get('decision_trace'):
                        with kernel.ws.time_limit(30): plateau = B.longer(row, envelopes['b2'], maximum_per_plateau=3, **config['plateau'])
                    else: plateau = {'bridges': [], 'status': 'no_trace'}
                except (ResourceLimit, kernel.ws.errors.TimeBudgetExceeded, *kernel.operation_error_types()) as error:
                    plateau = {'bridges': [], 'status': 'censored', 'reason': str(error)}
                except VerificationError as error:
                    if 'inconclusive' in str(error): plateau = {'bridges': [], 'status': 'inconclusive', 'reason': str(error)}
                    else:
                        save(directory/'QUARANTINED.json', {'source': row['id'], 'reason': str(error)}); raise
                write_checked(plateau_path, {'result': plateau})
            bridges.extend(plateau['bridges']); records.append({k: v for k, v in result.items() if k not in ('case', 'proofs')})
            print({'roots': len(records), 'bounds': sum(len(c['route_proofs']) for c in cases),
                'plateau_routes': len(bridges)}, flush=True)
    manifest = {'schema': D.VERSION, 'identity': {**identity, 'features': 'arithmetic-relations/5'}, 'cases': cases,
        'usage': 'fit-only feasible bounds; no training without resolved anchors and curriculum gate',
        'frozen_test_opened': False, 'promotion_ready': False}
    manifest['id'] = digest_json(manifest); _pin(directory/'dataset.json', manifest)
    _pin(directory/'anchor-rows.json', anchors)
    remaining = seconds-(time.monotonic()-started)
    if remaining < 125:
        save(directory/'progress.json', {'status': 'checkpointed_before_anchors', 'roots': len(records)}); return
    anchor_manifest = D.prepare(anchors, directory/'anchors', budget=Budget(**config['anchor_budget']),
        panel_size=12, maximum=192, workers=1, seconds=remaining)
    if anchor_manifest.get('status') == 'checkpointed': return
    data, _ = D.load(directory/'anchors'); bounds, _ = D.load(directory)
    old = load_json(module/config['inputs']['previous_batch']['path'])
    old_rows = load_json(module/config['inputs']['previous_teachers']['path'])
    counts = {'accepted_routes': old['counts']['accepted_routes']+len(bridges),
        'ancestry_components': len({r['component'] for r in old_rows} | {b['teacher_row']['component'] for b in bridges}),
        'multi_step_routes': old['counts']['multi_step_routes']+sum(b['bridge_steps'] > 1 for b in bridges),
        'temporary_growth_routes': old['counts']['temporary_growth_routes']+sum(b['teacher_row']['provenance']['temporary_growth'] for b in bridges)}
    save(directory/'report.json', {'schema': VERSION, 'status': 'complete', 'identity': identity, 'records': records,
        'root_count': len(chosen), 'bounds': int(bounds['train']['witness_floor_mask'].sum()), 'bound_panels': len(cases),
        'anchor_panels': len(anchor_manifest['cases']), 'resolved_anchors': int(data['train']['mask'].sum()),
        'resolved_multistep_anchors': int(((data['train']['steps'] > 1)*data['train']['mask']).sum()),
        'anchor_padding_masked': sum(12-len(c['actions']) for c in anchor_manifest['cases'] if 'tensors' in c),
        'anchor_cost_targets_masked': int((data['train']['cost_mask'] == 0).sum()),
        'plateau_routes_this_batch': len(bridges), 'combined_plateau_counts': counts,
        'curriculum_gate_passed': all(counts[k] >= v for k, v in config['curriculum_targets'].items()),
        'model_updates': False, 'inner_transfer_expression_access': False, 'production_promoted': False,
        'limits': ['root feasible routes are not substituted for delayed plateau routes',
                   'identical unguided sibling budgets; finite-graph values are best known',
                   'inconclusive and timing-dependent alternatives remain masked']})
