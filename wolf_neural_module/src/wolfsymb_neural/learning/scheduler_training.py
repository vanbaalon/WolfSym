"""Bounded float32 AdamW for the optional scheduler, never the frozen policy."""
from collections import Counter
import json
from pathlib import Path
import time

import numpy as np

from . import scheduler as M, scheduler_data as D
from .checkpoint import atomic, sha


def loss(p, batch, *, xp=np):
    residual = M.forward(p, batch['x'], xp=xp) - batch['y']
    error = xp.sum(residual * residual, axis=-1) * batch['mask']
    panel = xp.sum(error, axis=-1) / xp.maximum(xp.sum(batch['mask'], axis=-1), 1)
    return xp.mean(panel)


def panel_weights(part, rows):
    active = np.any(part['mask'] > 0, axis=-1)
    owners = [r['component'] for r in rows]
    # Each component gets equal mass; each eligible original panel gets equal
    # mass inside it; horizon variants share that panel's mass.
    sizes = Counter(owner for owner, live in zip(owners, active) if np.any(live))
    weight = np.array([live / max(1, live.sum()) / sizes.get(owner, 1)
                       for owner, live in zip(owners, active)], np.float64)
    if weight.sum() == 0:raise ValueError('scheduler has no observed labels')
    return weight / weight.sum()


def metrics(prediction, part, rows):
    mask = part['mask'];counts = np.maximum(mask.sum(axis=-1), 1)
    weights = panel_weights(part, rows)
    residual = prediction - part['y']
    mse = np.sum(residual ** 2 * mask[..., None], axis=-2) / counts[..., None]
    mae = np.sum(np.abs(residual) * mask[..., None], axis=-2) / counts[..., None]
    return {'joint_mse': float(np.sum(mse * weights[..., None])),
            'terminal_ratio_mse': float(np.sum(mse[..., 0] * weights)),
            'remaining_steps_mse': float(np.sum(mse[..., 1] * weights) * M.MAX_HORIZON ** 2),
            'terminal_ratio_mae': float(np.sum(mae[..., 0] * weights)),
            'remaining_steps_mae': float(np.sum(mae[..., 1] * weights) * M.MAX_HORIZON),
            'observed_action_horizons': int(mask.sum()), 'panels': len(mask),
            'ancestry_groups': len({r['component'] for r, w in zip(rows, weights) if w.sum() > 0}),
            'horizons': {str(h + 1): {'joint_mse': float(np.sum(mse[:, h] * weights[:, h, None]) / max(weights[:, h].sum(), 1e-20)),
                                    'observations': int(mask[:, h].sum())} for h in range(M.MAX_HORIZON)}}


def controls(train, rows):
    weights = panel_weights(train, rows)
    action_weights = weights[..., None] * train['mask'] / np.maximum(train['mask'].sum(axis=-1, keepdims=True), 1)
    means = np.sum(train['y'] * action_weights[..., None], axis=(0, 2)) / np.maximum(action_weights.sum(axis=(0, 2))[:, None], 1e-20)
    mean = np.sum(train['y'] * action_weights[..., None], axis=(0, 1, 2))
    return {'global': mean.astype(np.float32), 'per_horizon': means.astype(np.float32)}


def train(dataset, directory, *, parent_policy, seed=0, epochs=20, batch_size=256, seconds=3500, max_steps=None):
    if (type(epochs) is not int or not 1 <= epochs <= 20 or type(batch_size) is not int or not 1 <= batch_size <= 256
            or not 0 < seconds <= 3600 or max_steps is not None and (type(max_steps) is not int or max_steps < 0)):
        raise ValueError('scheduler training resource bound')
    import mlx.core as mx
    mx.set_memory_limit(24 << 30)
    data, source = D.load(dataset)
    if set(data) != {'train', 'validation'}:raise ValueError('scheduler requires separate validation')
    rows = {s: [r for r in source['cases'] if r['split'] == s] for s in data}
    flat = {k: v.reshape((-1, *v.shape[2:])) for k, v in data['train'].items()}
    probabilities = panel_weights(data['train'], rows['train']).reshape(-1)
    eligible = int((probabilities > 0).sum())
    baseline = controls(data['train'], rows['train'])
    control_metrics = {name: metrics(np.broadcast_to(value if value.ndim == 1 else value[None, :, None], data['validation']['y'].shape),
                                     data['validation'], rows['validation']) for name, value in baseline.items()}
    config = {'dataset_id': source['id'], 'parent_policy': parent_policy, 'seed': seed,
              'epochs': epochs, 'batch_size': batch_size, 'lr': 3e-4, 'weight_decay': .01,
              'sampler': 'ancestry_then_panel_then_horizon/1', 'selection': 'ancestry_balanced_joint_mse',
              'model_sha256': sha(Path(M.__file__)), 'training_sha256': sha(Path(__file__)),
              'loader_sha256': sha(Path(D.__file__)), 'precision': 'float32'}
    directory = Path(directory);directory.mkdir(parents=True, exist_ok=True)
    for source_path in (Path(__file__), Path(M.__file__), Path(D.__file__)):
        atomic(directory / 'sources' / (sha(source_path) + '.py'), source_path.read_bytes())
    rng = np.random.default_rng(seed);initial = M.initialize(seed)
    if (directory / 'checkpoint.json').exists():
        weights, manifest = M.load(directory, parent_policy=parent_policy);state = manifest['training']
        if state['configuration'] != config:raise ValueError('scheduler resume configuration differs')
        optimizer = M._artifact(directory, manifest['optimizer'],
                                {prefix + k: v.shape for prefix in ('m.', 'v.') for k, v in weights.items()})
        rng.bit_generator.state = state['rng']
    else:
        weights = initial;optimizer = {prefix + k: np.zeros_like(v) for prefix in ('m.', 'v.') for k, v in weights.items()}
        state = {'configuration': config, 'epoch': 0, 'position': 0, 'order': None, 'step': 0,
                 'unimproved': 0, 'best_validation': None, 'history': [], 'controls': control_metrics,
                 'initial_validation': metrics(M.forward(initial, data['validation']['x']), data['validation'], rows['validation'])}
    p = {k: mx.array(v) for k, v in weights.items()};opt = {k: mx.array(v) for k, v in optimizer.items()}
    sample = data['validation']['x'][:2]
    if not np.allclose(M.forward(weights, sample), np.asarray(M.forward(p, mx.array(sample), xp=mx)), atol=1e-5, rtol=1e-4):
        raise ValueError('scheduler precision preflight; use MLX_ENABLE_TF32=0')
    started = time.monotonic();last = started;jobs = 0
    def checkpoint(best=False):
        state['rng'] = rng.bit_generator.state
        return M.save(directory / 'best' if best else directory, {k: np.asarray(v) for k, v in p.items()},
                      parent_policy=parent_policy, training=state,
                      optimizer=None if best else {k: np.asarray(v) for k, v in opt.items()})
    while state['epoch'] < epochs and state['unimproved'] < 3:
        if state['order'] is None:
            state['order'] = rng.choice(len(flat['x']), size=eligible, replace=True, p=probabilities).tolist()
        while state['position'] < len(state['order']):
            if time.monotonic() - started > seconds - 1 or max_steps is not None and jobs >= max_steps:
                checkpoint();return {'status': 'checkpointed', 'step': state['step'], 'epoch': state['epoch']}
            indices = state['order'][state['position']:state['position'] + batch_size]
            b = {k: mx.array(v[indices]) for k, v in flat.items()}
            value, grads = mx.value_and_grad(lambda w: loss(w, b, xp=mx))(p)
            norm = mx.sqrt(sum(mx.sum(g * g) for g in grads.values()));mx.eval(value, norm)
            if not np.isfinite(float(value)) or not np.isfinite(float(norm)):raise ValueError('non-finite scheduler update')
            step = state['step'] + 1;clip = mx.minimum(1., 1. / mx.maximum(norm, 1e-12))
            for k in p:
                g = grads[k] * clip
                opt['m.' + k] = mx.contiguous(.9 * opt['m.' + k] + .1 * g)
                opt['v.' + k] = mx.contiguous(.999 * opt['v.' + k] + .001 * g * g)
                p[k] = mx.contiguous(p[k] * (1 - 3e-4 * .01) - 3e-4 * (opt['m.' + k] / (1 - .9 ** step)) /
                                     (mx.sqrt(opt['v.' + k] / (1 - .999 ** step)) + 1e-6))
            mx.eval(p, opt);state['step'] = step;state['position'] += len(indices);jobs += 1
            if time.monotonic() - last >= 240:checkpoint();last = time.monotonic()
        weights = {k: np.asarray(v) for k, v in p.items()}
        measured = metrics(M.forward(weights, data['validation']['x']), data['validation'], rows['validation'])
        score = measured['joint_mse']
        if not np.isfinite(score):raise ValueError('non-finite scheduler validation')
        improved = state['best_validation'] is None or score < state['best_validation'] - 1e-6
        if improved:state['best_validation'] = score
        state['unimproved'] = 0 if improved else state['unimproved'] + 1
        state['history'].append({'epoch': state['epoch'] + 1, 'step': state['step'], 'validation': measured})
        state['epoch'] += 1;state['position'] = 0;state['order'] = None
        checkpoint()
        if improved:checkpoint(True)
    weights = {k: np.asarray(v) for k, v in p.items()}
    sample = data['validation']['x']
    parity = bool(np.allclose(M.forward(weights, sample), np.asarray(M.forward(p, mx.array(sample), xp=mx)), atol=1e-5, rtol=1e-4))
    if not parity:raise ValueError('scheduler NumPy/MLX parity')
    selected, best = M.load(directory / 'best', parent_policy=parent_policy)
    report = {'schema': 'scheduler-training/1', 'configuration': config, 'executed_steps': state['step'],
              'selected_checkpoint': best['id'], 'selected_epoch': best['training']['epoch'],
              'initial_validation': state['initial_validation'], 'controls': state['controls'],
              'selected_validation': metrics(M.forward(selected, sample), data['validation'], rows['validation']),
              'history': state['history'], 'numpy_mlx_parity': parity, 'seconds': time.monotonic() - started,
              'peak_memory_bytes': mx.get_peak_memory(), 'parameters': sum(v.size for v in weights.values()),
              'policy_updates': False, 'production_promoted': False}
    atomic(directory / 'report.json', (json.dumps(report, indent=2) + '\n').encode())
    return report
