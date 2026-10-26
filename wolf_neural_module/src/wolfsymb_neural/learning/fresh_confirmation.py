"""Outcome-independent confirmation on unused instances of frozen fit ancestry.

This is an evaluation view, never an admission to the training registry. Only
metadata and isolation keys are needed to select it; expression decoding occurs
later, for the selected inputs. Familiar ancestry is not template transfer.
"""
from collections import Counter, defaultdict
import json
import sqlite3

import numpy as np

from ..serialization import digest_json
from . import inner_partition as P

VERSION = 'fresh-fit-confirmation/1'
STRATA = ('100_299', '300_999', '1000_10000')


def qualify_result(document):
    """Use public replay's domain contract, then eight guarded endpoint points.

    Native admission can retain guards from intermediate states as well as the
    endpoints. Public replay validates both supported trace-domain encodings.
    The older research-only guarded replay expects endpoint guards exclusively.
    """
    from .. import kernel
    from ..contracts import Budget
    from ..check import replay
    from .multistep import GuardedChecker
    budget = Budget(**document['budget']); source = kernel.decode(document['source_cbor'])
    value = replay(document)
    guards = [kernel.decode(c['expression_cbor']) for c in kernel.conditions(source, budget)]
    GuardedChecker(source, guards, budget, point_count=32).check(value)
    return {'public_trace_replay': True, 'independent_points': 8, 'passed': True}


def staging_index(path):
    """Read scalar metadata columns, without retrieving expression CBOR."""
    with sqlite3.connect(f'{path.resolve().as_uri()}?mode=ro', uri=True) as db:
        rows = db.execute("""SELECT descriptor, json_extract(result,'$.status'),
            json_extract(result,'$.row.id'),json_extract(result,'$.canonical'),
            json_extract(result,'$.renaming'),json_extract(result,'$.digest'),
            json_extract(result,'$.leaves'),json_extract(result,'$.stratum')
            FROM cases ORDER BY id""").fetchall()
    index = {}
    for descriptor, status, ident, canonical, renaming, structural, leaves, stratum in rows:
        descriptor = json.loads(descriptor); key = digest_json(descriptor)
        if key in index: raise ValueError('duplicate staged descriptor')
        index[key] = {'descriptor': descriptor, 'status': status, 'id': ident,
            'canonical': canonical, 'renaming': renaming, 'digest': structural,
            'leaves': leaves, 'stratum': stratum}
    return index


def select(rows, index, base_cases, families, partition, *, identity, protected_keys=(), protected_digests=(),allow_shortages=False):
    """Freeze two unused inputs per fit group; fail closed on unknown lineage.

    One input is small, one prefers a larger available stratum. All choices are
    hash ordered before any solver outcomes. Related coefficient instances keep
    their original family; no transformation-parent link is invented.
    """
    P.validate(partition)
    if not partition['coverage_gate_passed']: raise ValueError('partition gate failed')
    fit = {m: g for g in partition['groups'] if g['inner_split'] == 'fit' for m in g['members']}
    blocked = {k: set() for k in ('canonical', 'renaming', 'digest')}
    blocked['renaming'].update(protected_keys); blocked['digest'].update(protected_digests)
    known_ids = {r['id'] for r in base_cases}
    used_families = {r['family'] for r in base_cases}
    if not used_families <= families.keys(): raise ValueError('missing trained family metadata')
    # Every referenced garden family must be linked to a screened constructor.
    # This covers intermediate training states via their equivalence family.
    anchors = defaultdict(list)
    for ident in sorted(used_families):
        family = families[ident]; provenance = family['provenance']
        key = digest_json(provenance.get('descriptor'))
        old = index.get(key)
        if (family['status'] != 'admitted' or old is None or old['status'] != 'screened'
                or provenance.get('student_root_id', provenance.get('seed_id')) != old['id']
                or provenance.get('external_expression_used') is not False):
            raise ValueError('unresolved trained-family isolation')
        current = old['digest']
        segments = provenance.get('student_segments', ())
        if provenance.get('student_trace'):
            segments = ({'source_digest': provenance['student_source_digest'], 'trace': provenance['student_trace']},)
        for segment in segments:
            if segment['source_digest'] != current: raise ValueError('broken family ancestry chain')
            for step in segment['trace']:
                if step['action']['source'] != current: raise ValueError('broken family ancestry trace')
                current = step['after']
        if current != provenance['root_digest']: raise ValueError('family root is not its recorded descendant')
        for kind in blocked: blocked[kind].add(old[kind])
    # Also block unused non-fit inputs: cross-role equivalence is not freshness.
    for old in index.values():
        descriptor = old['descriptor']
        if old['status'] == 'screened' and (descriptor['component'] not in fit or descriptor['split'] != 'train'):
            for kind in blocked: blocked[kind].add(old[kind])
    for row in base_cases:
        if row['split'] == 'train' and row['provenance'].get('source') == 'original_constructor':
            if P.role(row, partition) == 'fit':
                d = row['provenance']['descriptor']
                anchors[(row['component'], d['schema'], d['family'])].append(row['id'])
    candidates = defaultdict(list); exclusions = Counter()
    for row in rows:
        if row['component'] not in fit: continue
        p = row['provenance']; d = p.get('descriptor', {}); old = index.get(digest_json(d))
        if (row['split'] != 'train' or row.get('evaluation_only') or p.get('external_expression_used') is not False
                or p.get('source') != 'original_constructor' or d.get('component') != row['component']
                or d.get('split') != row['split'] or old is None or old['status'] != 'screened'
                or old['id'] != row['id']):
            raise ValueError('candidate source/role differs from staged metadata')
        parent = anchors.get((row['component'], d['schema'], d['family']))
        if row['id'] in known_ids or any(old[k] in blocked[k] for k in blocked):
            exclusions['prior_or_reserved_equivalent'] += 1; continue
        if not parent:
            exclusions['no_registered_same_recipe_parent'] += 1; continue
        if old['stratum'] not in STRATA:
            exclusions['outside_confirmation_size'] += 1; continue
        if any(not old[k] for k in blocked): raise ValueError('missing isolation key')
        candidates[fit[row['component']]['canonical_component']].append({**old,
            'component': row['component'], 'family_parent_id': min(parent),
            'parent_relation': 'same_constructor_recipe; different instance, not an algebraic derivation',
            'source_split': 'train', 'evaluation_only': True, 'training_admitted': False})
    selected = []; seen = {k: set(v) for k, v in blocked.items()}; coverage = {};shortages={}
    groups = sorted({g['canonical_component'] for g in fit.values()})
    for group in groups:
        choices = sorted(candidates[group], key=lambda r: digest_json([VERSION, r['id']]))
        coverage[group] = dict(Counter(r['stratum'] for r in choices))
        for preferences in (('100_299', '300_999', '1000_10000'), ('1000_10000', '300_999', '100_299')):
            available = [r for r in choices if all(r[k] not in seen[k] for k in seen)]
            winner = next((r for s in preferences for r in available if r['stratum'] == s), None)
            if winner is None:
                if not allow_shortages:raise ValueError('insufficient unused fit inputs: '+group)
                shortages[group]=shortages.get(group,0)+1;continue
            selected.append(winner)
            for k in seen: seen[k].add(winner[k])
    result = {'schema': VERSION, 'identity': identity, 'inner_partition': partition['id'],
        'cases': selected, 'available_by_group': coverage, 'exclusions': dict(exclusions),
        'selection': 'two per fit group; small then largest available stratum; hashed input ID',
        'training_admitted': False, 'evaluation_only': True, 'frozen_test_expression_access': False,
        'inner_transfer_expression_access': False, 'solver_outcomes_used': False,
        'scope': 'new mathematical instances within familiar constructor ancestry; not template transfer'}
    if allow_shortages:result['shortages']=shortages
    result['id'] = digest_json(result)
    return result


def schedule(cohort, seeds, seconds, order_seed):
    """Paired randomized orders, deterministic across interrupted resumes."""
    if not seeds or len(set(seeds)) != len(seeds) or len(set(seconds)) != len(seconds):
        raise ValueError('duplicate or missing comparison blocks')
    rng = np.random.default_rng(order_seed); requests = []
    for seed in seeds:
        pairs = [(r['id'], s) for r in cohort['cases'] for s in seconds]
        for i in rng.permutation(len(pairs)):
            ident, allowance = pairs[i]
            for arm in rng.permutation(['b2', 'policy']):
                requests.append({'case': ident, 'seconds': allowance, 'seed': seed, 'arm': str(arm)})
    return requests


def summarize(cohort, observations, requests, *, bootstrap_samples=4000, censored=()):
    """Average paired blocks within instances, then cluster by ancestry group.

    Confidence intervals resample whole components. Seeds are repeated model /
    timing blocks, not additional independent mathematical families.
    """
    key = lambda r: (r['case'], r['seconds'], r['seed'], r['arm'])
    expected = {key(r) for r in requests}; by = {key(r): r for r in observations}
    missing = {key(r) for r in censored}
    if (len(by) != len(observations) or len(missing) != len(censored) or missing & by.keys()
            or set(by) | missing != expected):
        raise ValueError('incomplete or duplicate paired observations')
    cases = {r['id']: r for r in cohort['cases']}; pairs = []; incomplete = []
    for ident, seconds, seed in sorted({k[:3] for k in expected}):
        if any((ident, seconds, seed, arm) in missing for arm in ('b2', 'policy')):
            incomplete.append({'case': ident, 'seconds': seconds, 'seed': seed}); continue
        b2, policy = (by[ident, seconds, seed, arm] for arm in ('b2', 'policy'))
        if (b2['before'] != policy['before'] or b2['before'] != cases[ident]['leaves']
                or not all(r['path_replayed'] for r in (b2, policy))):
            raise ValueError('paired input/check differs')
        gain = (b2['after']-policy['after'])/b2['before']
        pairs.append({'case': ident, 'component': cases[ident]['component'], 'seed': seed,
            'seconds': seconds, 'root_normalized_gain': gain,
            'b2_after': b2['after'], 'policy_after': policy['after']})
    comparisons = {}
    for seconds in sorted({r['seconds'] for r in pairs}):
        rows = [r for r in pairs if r['seconds'] == seconds]; groups = defaultdict(list); instances = defaultdict(list)
        for r in rows: instances[r['component'], r['case']].append(r['root_normalized_gain'])
        for (component, _), values in instances.items(): groups[component].append(float(np.mean(values)))
        means = np.array([np.mean(v) for _, v in sorted(groups.items())])
        boot = np.random.default_rng(0).choice(means, (bootstrap_samples, len(means)), replace=True).mean(axis=1)
        comparisons[str(seconds)] = {'pairs': len(rows), 'components': len(groups),
            'wins': sum(r['root_normalized_gain'] > 0 for r in rows),
            'ties': sum(r['root_normalized_gain'] == 0 for r in rows),
            'losses': sum(r['root_normalized_gain'] < 0 for r in rows),
            'mean_root_normalized_gain': float(np.mean(means)),
            'component_clustered_95_ci': np.quantile(boot, [.025, .975]).tolist(),
            'by_component': {g: float(np.mean(v)) for g, v in sorted(groups.items())},
            'by_seed': {str(s): float(np.mean([r['root_normalized_gain'] for r in rows if r['seed'] == s]))
                        for s in sorted({r['seed'] for r in rows})}}
    return {'comparisons': comparisons, 'pairs': pairs,
        'censored_requests': list(censored), 'incomplete_pairs': incomplete,
        'confidence_scope': 'component-clustered exploratory interval on familiar ancestry; model seeds averaged within groups',
        'paths_replayed': len(observations), 'model_updates': False, 'production_promoted': False}
