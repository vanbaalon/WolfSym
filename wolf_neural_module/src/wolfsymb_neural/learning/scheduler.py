"""Optional joint-witness scheduling heads; frozen policy semantics are unchanged.

NumPy is the inference specification. Neither prediction is a mathematical
bound. The checkpoint has its own schema and is bound to a parent policy ID.
"""
import json
from pathlib import Path

import numpy as np

from ..serialization import digest_json
from .checkpoint import atomic, sha, write_tensors, read_tensors, unique_pairs

VERSION = 'joint-witness-scheduler/1'
FEATURES = 'arithmetic-relations/5+horizon/1'
MAX_HORIZON = 8
DIMENSION = 414
CONTEXT = 394
QUANTIZATION = 1e-6
CONTRACT = {
    'features': FEATURES, 'dimension': DIMENSION, 'max_horizon': MAX_HORIZON,
    'outputs': ['terminal_ratio', 'remaining_steps/8'],
    'selected_action_included': True, 'work_penalty': .01, 'cost_weight': .1,
    'terminal_ratio_clip': [0, 16], 'remaining_steps_clip': [1, 'H'],
    'queue_quantization': QUANTIZATION, 'rounding': 'nearest_ties_even',
    'tie_break': 'action_id', 'usage': 'engineering_only',
}


def initialize(seed=0):
    rng = np.random.default_rng(seed)
    return {'input.w': rng.normal(0, .002, (DIMENSION, 2)).astype(np.float32),
            'input.b': np.array([1, 1 / MAX_HORIZON], np.float32),
            **{'typed.' + name: np.zeros((CONTEXT, size * 2), np.float32)
               for name, size in (('op', 11), ('inner', 6), ('coeff', 3))}}


def features(x, horizon):
    x = np.asarray(x, np.float32)
    h = np.asarray(horizon)
    if (x.shape[-1] != 413 or not np.isfinite(x).all() or
            not np.isfinite(h).all() or np.any(h != np.floor(h)) or np.any((h < 1) | (h > MAX_HORIZON))):
        raise ValueError('scheduler feature/horizon contract')
    h = np.broadcast_to(h, x.shape[:-1]).astype(np.float32)
    return np.concatenate((x, h[..., None] / MAX_HORIZON), axis=-1)


def forward(p, x, *, xp=np):
    out = x @ p['input.w'] + p['input.b']
    context = xp.concatenate((x[..., :384], x[..., 403:412], x[..., 413:414]), axis=-1)
    op = xp.concatenate((x[..., 384:394], x[..., 412:413]), axis=-1)
    for name, typed in (('op', op), ('inner', x[..., 394:400]), ('coeff', x[..., 400:403])):
        value = (context @ p['typed.' + name]).reshape((*x.shape[:-1], typed.shape[-1], 2))
        out = out + xp.sum(value * typed[..., None], axis=-2)
    if xp is np and not np.isfinite(out).all():
        raise ValueError('non-finite scheduler predictions')
    return out


def decoded(predictions, horizon):
    p = np.asarray(predictions, np.float32)
    h = np.asarray(horizon)
    if (p.shape[-1] != 2 or not np.isfinite(p).all() or not np.isfinite(h).all()
            or np.any(h != np.floor(h)) or np.any((h < 1) | (h > MAX_HORIZON))):
        raise ValueError('invalid scheduler predictions/horizon')
    return np.stack((np.clip(p[..., 0], 0, 16),
                     np.clip(p[..., 1] * MAX_HORIZON, 1, h)), axis=-1)


def priority(*, source_ratio, prefix_depth, benefit, log_seconds, remaining_seconds,
             horizon, prediction=None, mode='legacy'):
    """Queue units: root-normalized endpoint size + unscaled action count + time."""
    if (mode not in ('legacy', 'decomposed') or not all(np.isfinite(v) for v in
            (source_ratio, prefix_depth, benefit, log_seconds, remaining_seconds))
            or source_ratio <= 0 or prefix_depth < 0 or prefix_depth != int(prefix_depth)
            or remaining_seconds <= 0):
        raise ValueError('scheduler priority contract')
    if mode == 'decomposed':
        if prediction is None:raise ValueError('decomposed score requires joint predictions')
        terminal, steps = decoded(prediction, horizon)
        score = source_ratio * float(terminal) + .01 * (prefix_depth + float(steps))
    else:
        score = source_ratio * (1 - np.clip(benefit, 0, 1)) + .01 * (prefix_depth + 1)
    score += .1 * np.exp2(np.clip(log_seconds, -30, 30)) / max(1e-6, remaining_seconds)
    return int(np.rint(np.clip(score, -1000., 1e12) / QUANTIZATION))


def _identifier(value):
    return isinstance(value, str) and len(value) == 64 and all(c in '0123456789abcdef' for c in value)


def _artifact(directory, artifact, expected):
    name, checksum = artifact['file'], artifact['sha256']
    path = directory / name
    if (not _identifier(checksum) or name != checksum + '.safetensors' or path.is_symlink()
            or not path.resolve().is_relative_to(directory.resolve()) or sha(path) != checksum):
        raise ValueError('scheduler artifact checksum/path')
    return read_tensors(path, expected)


def save(directory, parameters, *, parent_policy, training=None, optimizer=None):
    if not _identifier(parent_policy):raise ValueError('scheduler requires parent policy identity')
    expected = {k: v.shape for k, v in initialize().items()}
    if set(parameters) != set(expected) or any(parameters[k].shape != s for k, s in expected.items()):
        raise ValueError('scheduler parameter shapes')
    directory = Path(directory);directory.mkdir(parents=True, exist_ok=True)
    def artifact(name, values):
        pending = directory / (name + '.pending');write_tensors(pending, values)
        checksum = sha(pending);dest = directory / (checksum + '.safetensors');pending.replace(dest)
        return {'file': dest.name, 'sha256': checksum}
    manifest = {'schema': VERSION, 'contract': CONTRACT, 'parent_policy': parent_policy,
                'weights': artifact('weights', parameters), 'training': training or {},
                'production_promoted': False}
    if optimizer is not None:
        if set(optimizer) != {prefix + k for prefix in ('m.', 'v.') for k in expected} or any(
                optimizer[prefix + k].shape != s for prefix in ('m.', 'v.') for k, s in expected.items()):
            raise ValueError('scheduler optimizer shapes')
        manifest['optimizer'] = artifact('optimizer', optimizer)
    manifest['id'] = digest_json(manifest)
    atomic(directory / 'checkpoint.json', (json.dumps(manifest, indent=2) + '\n').encode())
    return manifest


def load(directory, *, parent_policy=None):
    directory = Path(directory);path = directory / 'checkpoint.json'
    if path.is_symlink() or path.stat().st_size > 1 << 20:raise ValueError('scheduler manifest bound/path')
    m = json.loads(path.read_text(), object_pairs_hook=unique_pairs);body = dict(m);ident = body.pop('id')
    if (digest_json(body) != ident or body['schema'] != VERSION or body['contract'] != CONTRACT
            or not _identifier(body['parent_policy']) or body['production_promoted'] is not False
            or parent_policy is not None and body['parent_policy'] != parent_policy):
        raise ValueError('incompatible scheduler checkpoint/parent')
    p = _artifact(directory, body['weights'], {k: v.shape for k, v in initialize().items()})
    return p, m


class SchedulerPolicy:
    def __init__(self, directory, *, parent_policy):
        self.parameters, self.manifest = load(directory, parent_policy=parent_policy)
        self._native = None
        for v in self.parameters.values():v.flags.writeable = False

    def install(self, session, *, parent_policy, mode='legacy'):
        from .. import kernel
        if parent_policy != self.manifest['parent_policy']:raise ValueError('scheduler parent policy differs')
        module = kernel.ws._core.neural
        if module.capabilities().get('scheduler') != VERSION:raise ValueError('native scheduler unavailable')
        if self._native is None:
            self._native = module.Scheduler(*[self.parameters[k].ravel().tolist()
                for k in ('input.w', 'input.b', 'typed.op', 'typed.inner', 'typed.coeff')])
        session.use_scheduler(self._native, mode)
