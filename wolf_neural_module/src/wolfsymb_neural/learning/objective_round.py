"""Matched-update objective experiments, with independent safe resume per fit."""
import math
from pathlib import Path
import time

import numpy as np

from ..serialization import digest_json, load_json
from . import controller as M
from . import controller_training as T
from . import controller_data as D
from .checkpoint import sha
from .performance import constant_cost, save


def train(dataset, directory, config, *, seconds=3500):
    if not 0 < seconds <= 3600:
        raise ValueError('objective job bound')
    started = time.monotonic()
    dataset, directory = Path(dataset), Path(directory)
    manifest = D._manifest(dataset / 'dataset.json')
    rows = [r for r in manifest['cases'] if r['split'] == 'train' and 'tensors' in r]
    settings = config['training']
    # The trainer cannot stop for three unimproved epochs before epoch four:
    # its first epoch always initializes best_validation. Four epochs give a
    # fixed update count without changing the existing resume protocol.
    if settings['epochs'] != 4 or settings['export'] != 'final_matched_updates':
        raise ValueError('matched control requires exactly four epochs')
    expected_steps = 4 * math.ceil(len(rows) / settings['batch_size'])
    identity = {'schema': 'matched-objective-training/1', 'dataset_id': manifest['id'],
                'dataset_sha256': sha(dataset / 'dataset.json'), 'config': config['training'],
                'variants': config['variants'], 'source_sha256': {Path(p).name: sha(p) for p in
                    (__file__, T.__file__, M.__file__, D.__file__)}}
    pin = directory / 'identity.json'
    if pin.exists() and load_json(pin) != identity:
        raise ValueError('objective sources/configuration changed; choose a new run')
    save(pin, identity)
    results = []
    for variant, objective in config['variants'].items():
        for seed in settings['seeds']:
            target = directory / 'fits' / variant / f'seed-{seed}'
            model = directory / 'models' / variant / f'seed-{seed}' / 'best'
            job = directory / 'jobs' / f'{variant}-{seed}.json'
            if job.exists():
                record = load_json(job)
                for key in ('training_report', 'export'):
                    if sha(directory / record[key]['path']) != record[key]['sha256']:
                        raise ValueError('completed objective job changed')
                M.load(model)
                results.append(record)
                continue
            remaining = seconds - (time.monotonic() - started)
            if remaining < 2:
                return {'status': 'checkpointed', 'completed': len(results)}
            report = T.train(dataset, target, seed=seed, width=settings['width'], conditional=settings['conditional'],
                             epochs=4, batch_size=settings['batch_size'], seconds=min(1100, remaining),
                             mode=settings['mode'], semantic_weight=settings['semantic_weight'],
                             sampler=settings['sampler'], selection_metric='objective_mean_best_known_regret', **objective)
            if report.get('status') == 'checkpointed':
                return {'status': 'checkpointed', 'completed': len(results), 'fit': str(target)}
            if report['executed_steps'] != expected_steps or not report['numpy_mlx_parity']:
                raise ValueError('matched update count or parity failed')
            parameters, final = M.load(target)  # deliberately not validation-selected best/
            frozen = constant_cost(parameters, settings['width'], settings['common_inference_log_seconds'])
            before = M.forward(parameters, np.eye(final['dimension'], dtype=np.float32))
            after = M.forward(frozen, np.eye(final['dimension'], dtype=np.float32))
            np.testing.assert_array_equal(before[:, [0, 2]], after[:, [0, 2]])
            exported = M.save(model, frozen, width=settings['width'], training={
                'configuration': {**report['configuration'], 'comparison_selection': 'final_matched_updates'},
                'step': expected_steps, 'parent_checkpoint_id': final['id'],
                'common_inference_log_seconds': settings['common_inference_log_seconds']})
            record = {'variant': variant, 'seed': seed, 'steps': expected_steps,
                      'numpy_mlx_parity': True, 'final_validation': report['history'][-1]['validation'],
                      'training_report': {'path': str((target / 'report.json').relative_to(directory)), 'sha256': sha(target / 'report.json')},
                      'export': {'path': str((model / 'checkpoint.json').relative_to(directory)), 'sha256': sha(model / 'checkpoint.json')},
                      'checkpoint_id': exported['id']}
            save(job, record)
            results.append(record)
    result = {'schema': identity['schema'], 'status': 'complete', 'identity_id': digest_json(identity),
              'expected_steps_per_fit': expected_steps, 'runs': results,
              'validation_selected_exports': False, 'equal_update_count': True,
              'frozen_test_opened': False, 'production_promoted': False}
    save(directory / 'report.json', result)
    return result
