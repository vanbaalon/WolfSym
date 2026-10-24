"""Small TRAIN preference-capacity test; never exports a deployable checkpoint.

Use checked observed paths, retaining the best witnessed utility per first
action. Unknown alternatives are absent, not labeled bad. This fit establishes
only whether existing features can memorize a narrow preference fixture.
"""
from collections import defaultdict
from pathlib import Path
import time

import numpy as np

from .. import kernel
from ..contracts import Action, Budget
from ..errors import ResourceLimit
from ..serialization import load_json
from . import controller as M
from .arithmetic import Encoder
from .checkpoint import sha
from .decision_pilot import read_checked
from .performance import save
from .search_diagnostics import GraphArchive


def design(x):
    x = np.asarray(x, np.float32)
    if x.ndim != 2 or x.shape[1] != 413 or not np.isfinite(x).all():raise ValueError('policy design contract')
    context = np.concatenate((x[:, :384], x[:, 403:412]), axis=-1)
    op = np.concatenate((x[:, 384:394], x[:, 412:413]), axis=-1)
    return np.concatenate((x, *[(context[:, :, None] * tags[:, None, :]).reshape(len(x), -1)
        for tags in (op, x[:, 394:400], x[:, 400:403])]), axis=-1)


def fit_preferences(differences, base_margins, good_ids, bad_ids, *, rcond=1e-6, margin=1.):
    d = np.asarray(differences, np.float32);b = np.asarray(base_margins, np.float32)
    if (d.ndim != 2 or not 1 <= len(d) <= 512 or b.shape != (len(d),)
            or len(good_ids) != len(d) or len(bad_ids) != len(d) or not np.isfinite(d).all()
            or not np.isfinite(b).all() or not 0 < rcond < 1 or not 0 < margin <= 10):
        raise ValueError('preference fit contract')
    delta, _, rank, singular = np.linalg.lstsq(d.astype(np.float64), margin - b.astype(np.float64), rcond=rcond)
    delta = delta.astype(np.float32)
    if not np.isfinite(delta).all():raise ValueError('non-finite preference fit')
    return delta, {'rank': int(rank), 'pairs': len(d), 'exact_feature_aliases': int(np.all(d == 0, axis=1).sum()),
                   'delta_l2': float(np.linalg.norm(delta.astype(np.float64))),
                   'maximum_margin_residual': float(np.max(np.abs((d @ delta + b) - margin))),
                   'largest_singular_value': float(singular[0]) if len(singular) else None}


def quantized_accuracy(good_scores, bad_scores, good_ids, bad_ids, step=.001):
    good = np.rint(np.asarray(good_scores, np.float32) / step)
    bad = np.rint(np.asarray(bad_scores, np.float32) / step)
    correct = (good > bad) | ((good == bad) & (np.array(good_ids) < np.array(bad_ids)))
    return float(np.mean(correct))


def run(prepared, runs, output, config):
    prepared, runs, output = map(Path, (prepared, runs, output))
    if output.exists():raise FileExistsError('preference diagnostic is immutable')
    started = time.monotonic();base = load_json(prepared / 'prepared.json');timed = load_json(runs / 'report.json')
    if timed['identity']['prepared_sha256'] != sha(prepared / 'prepared.json') or timed['status'] != 'complete':
        raise ValueError('preference source identity')
    parameters, policy = M.load(base['checkpoint_directory'])
    if policy['id'] != base['identity']['checkpoint'] or policy['width'] != 0 or 'policy.op' not in parameters:
        raise ValueError('probe requires the frozen conditional linear policy')
    documents = defaultdict(list)
    for record in timed['observations']:
        if record['method'] not in ('b2', 'policy', 'oracle'):continue
        path = runs / record['artifact']
        if sha(path) != record['sha256'] or not record['path_replayed']:raise ValueError('preference observation changed')
        documents[record['case']].append(read_checked(path)['envelope']['result'])
    groups = defaultdict(list);unresolved = 0
    for row in base['cases']:
        path = prepared / row['artifact']
        if row['split'] != 'train' or sha(path) != row['sha256']:raise ValueError('preference crossed TRAIN/identity boundary')
        case = read_checked(path);best = {};catalogue = {a['id']: a for a in case['root_catalogue']}
        sources = documents[row['id']]
        if row['teacher_qualified']:sources = [*sources, case['qualification']['result']]
        for result in sources:
            if not result['trace']:continue
            action = result['trace'][0]['action'];ident = action['id']
            if ident not in catalogue:unresolved += 1;continue
            if result['complexity_before'] != row['before']:raise ValueError('preference source scale')
            utility = result['complexity_after'] / row['before'] + .01 * len(result['trace'])
            if ident not in best or utility < best[ident]['utility']:
                best[ident] = {'action': action, 'utility': utility, 'steps': len(result['trace']),
                              'endpoint': result['output_digest'], 'terminal_cost': result['complexity_after']}
        pairs = [(a, b) for a in sorted(best) for b in sorted(best) if best[b]['utility'] - best[a]['utility'] >= config['minimum_gap']]
        if pairs:groups[row['component']].append({'row': row, 'best': best, 'pairs': pairs})
    ordered = [g[i] for i in range(max(map(len, groups.values()), default=0))
               for _, g in sorted((k, sorted(v, key=lambda c: c['row']['id'])) for k, v in groups.items()) if i < len(g)]
    if len(ordered) < config['panels']:raise ValueError('not enough informative TRAIN panels for the frozen probe')
    frames = [];unsupported = [];budget = Budget(seconds=10, **base['identity']['config']['budget'])
    with GraphArchive(base['garden_directory']) as archive:
        for frame in ordered:
            row = frame['row'];source = archive.node(row['root'])[0];actions = [frame['best'][a]['action'] for a in sorted(frame['best'])]
            try:
                x = Encoder().prepare(source, budget=budget).actions([Action.from_dict(a) for a in actions], budget=budget,
                    conditions=kernel.conditions(source, budget))
            except ResourceLimit as error:
                unsupported.append({'root': row['id'], 'reason': str(error)});continue
            phi = design(x);scores = M.forward(parameters, x)[:, 0]
            packed = np.concatenate((parameters['input.w'][:, 0], *[parameters['policy.' + k].reshape(-1) for k in ('op', 'inner', 'coeff')]))
            if not np.allclose(phi @ packed + parameters['input.b'][0], scores, atol=1e-5, rtol=1e-4):
                raise ValueError('probe design changes frozen inference semantics')
            frames.append({**frame, 'ids': sorted(frame['best']), 'phi': phi, 'scores': scores})
            if len(frames) == config['panels']:break
    if len(frames) != config['panels']:raise ValueError('not enough supported TRAIN panels')
    differences = [];base_margins = [];good_ids = [];bad_ids = [];good_features = [];bad_features = [];good_scores = [];bad_scores = []
    witness_rows = []
    for frame in frames:
        indices = {ident: i for i, ident in enumerate(frame['ids'])}
        for a, b in frame['pairs']:
            i, j = indices[a], indices[b]
            differences.append(frame['phi'][i] - frame['phi'][j]);base_margins.append(frame['scores'][i] - frame['scores'][j])
            good_ids.append(a);bad_ids.append(b);good_features.append(frame['phi'][i]);bad_features.append(frame['phi'][j])
            good_scores.append(frame['scores'][i]);bad_scores.append(frame['scores'][j])
            witness_rows.append({'root': frame['row']['id'], 'component': frame['row']['component'],
                                 'preferred': frame['best'][a], 'other': frame['best'][b]})
    if len(differences) > config['max_pairs']:raise ValueError('probe pair bound; use a newly declared sampling contract')
    delta, fitting = fit_preferences(differences, base_margins, good_ids, bad_ids, rcond=config['rcond'], margin=config['margin'])
    before = quantized_accuracy(good_scores, bad_scores, good_ids, bad_ids, config['quantization'])
    after = quantized_accuracy(np.array(good_scores) + np.array(good_features) @ delta,
                               np.array(bad_scores) + np.array(bad_features) @ delta, good_ids, bad_ids, config['quantization'])
    report = {'schema': config['schema'], 'configuration': config, 'preparation_sha256': sha(prepared / 'prepared.json'),
        'timed_report_sha256': sha(runs / 'report.json'), 'source_sha256': sha(__file__), 'frozen_policy': policy['id'],
        'informative_available_roots': len(ordered), 'informative_available_components': len(groups),
        'panels': len(frames), 'components': len({f['row']['component'] for f in frames}), 'pairs': len(differences),
        'unresolved_first_actions_excluded': unresolved, 'unsupported_frames': unsupported,
        'frozen_policy_pair_accuracy': before, 'fitted_pair_accuracy': after, 'passed_memorization_gate': after >= config['required_accuracy'],
        'fitting': fitting, 'seconds': time.monotonic() - started, 'witnesses': witness_rows,
        'scope': 'TRAIN observed-pair memorization only; no inner-component transfer or live-choice claim',
        'runtime_model_updated': False, 'runtime_checkpoint_exported': False, 'frozen_test_access': False}
    save(output, report);return report
