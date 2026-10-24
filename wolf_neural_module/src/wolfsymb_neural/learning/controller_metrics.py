"""Objective-specific panel diagnostics; unknown live choices stay unknown.

These are benefit-head panel rankings, not predictions of the full pending
queue (which also uses cost, depth and root normalization). Search telemetry
records the actual queue selections separately.
"""
import numpy as np

VERSION = 'controller-metrics/3'
OBJECTIVES = ('terminal', 'ns2', 'b2_advantage')
SELECTION_METRICS = ('objective_policy_ce', 'objective_mean_best_known_regret',
                     'policy_ce', 'mean_best_known_regret')


def target(batch, objective):
    if objective not in OBJECTIVES:
        raise ValueError('unknown controller objective')
    values = batch['ns2_benefit'] if objective == 'ns2' else batch['benefit']
    mask = np.asarray(batch['mask']) > 0
    if objective == 'b2_advantage':
        values = values - batch['reference_gain'][:, None]
        mask = mask & (batch['reference_known'][:, None] > 0)
    return np.asarray(values), mask


def evaluate_scores(scores, batch, action_ids, *, objective='terminal',
                    quantization=.001, live_choices=None):
    """Report known-only and unmasked benefit-head choices independently.

    Optional live_choices are actual panel indices from an observed decision;
    never substitute the best resolved candidate when that choice is unknown.
    """
    scores = np.asarray(scores)
    if scores.ndim != 2 or scores.shape != np.shape(batch['mask']):
        raise ValueError('metric panel shape')
    if not np.isfinite(scores).all() or not np.isfinite(quantization) or quantization <= 0:
        raise ValueError('non-finite metric scores or quantization')
    values, mask = target(batch, objective)
    if values.shape != scores.shape or len(action_ids) != len(scores):
        raise ValueError('metric candidate correspondence')
    if not np.isfinite(values[mask]).all():
        raise ValueError('non-finite observed target')
    if live_choices is not None and len(live_choices) != len(scores):
        raise ValueError('live choice correspondence')
    regrets, informative, ce, uniform, errors = [], [], [], [], []
    live_regrets = []; choices = []; known_choices = []; available = resolved = 0
    for row, (prediction, truth, known, ids) in enumerate(zip(scores, values, mask, action_ids)):
        if (len(ids) > len(prediction) or len(set(ids)) != len(ids)
                or any(not isinstance(i, str) or not i for i in ids)
                or np.any(known[len(ids):])):
            raise ValueError('metric candidate correspondence')
        available += len(ids); resolved += int(known.sum())
        if not ids:
            choices.append(None); known_choices.append(None); live_regrets.append(None)
            continue
        key = lambda i: (-int(np.rint(float(prediction[i]) / quantization)), ids[i])
        live = min(range(len(ids)), key=key) if live_choices is None else live_choices[row]
        if type(live) not in (int, np.int32, np.int64) or not 0 <= live < len(ids):
            raise ValueError('live choice outside candidate panel')
        choices.append(int(live))
        indices = np.flatnonzero(known)
        if not len(indices):
            known_choices.append(None); live_regrets.append(None)
            continue
        selected = min(indices, key=key); known_choices.append(int(selected))
        best = float(truth[indices].max())
        regrets.append(best - float(truth[selected]))
        informative.append(float(np.ptp(truth[indices])) > .001)
        live_regrets.append(best - float(truth[live]) if known[live] else None)
        logits = prediction[indices].astype(np.float64) / .05
        log_prob = logits - logits.max()
        log_prob -= np.log(np.exp(log_prob).sum())
        weights = truth[indices].astype(np.float64) / .05
        weights = np.exp(weights - weights.max()); weights /= weights.sum()
        ce.append(float(-np.sum(weights * log_prob)))
        uniform.append(float(np.log(len(indices))))
        errors.extend((prediction[indices].astype(np.float64) - truth[indices]) ** 2)
    regrets = np.asarray(regrets); informative = np.asarray(informative, dtype=bool)
    resolved_live = [r for r in live_regrets if r is not None]
    mean = lambda xs: float(np.mean(xs)) if len(xs) else None
    return {'schema': VERSION, 'objective': objective,
            'ranking_contract': 'benefit-head-quantized-action-id/1',
            'policy_ce': mean(ce), 'uniform_ce': mean(uniform), 'prediction_mse': mean(errors),
            'mean_best_known_regret': mean(regrets), 'tie_aware_accuracy': mean(regrets <= .001),
            'informative_panels': int(informative.sum()),
            'informative_regret': mean(regrets[informative]),
            'informative_accuracy': mean(regrets[informative] <= .001),
            'panels': len(scores), 'observed_panels': len(regrets),
            'available_candidates': available, 'observed_candidates': resolved,
            'observed_label_coverage': resolved / available if available else None,
            'known_choice_indices': known_choices, 'live_choice_indices': choices,
            'live_choice_known': len(resolved_live),
            'live_choice_unknown': sum(i is not None for i in choices) - len(resolved_live),
            'live_choice_regrets': live_regrets,
            'live_known_mean_regret': mean(resolved_live)}


def evaluate(parameters, batch, action_ids, *, objective='terminal'):
    from . import controller
    scores = controller.forward(parameters, batch['x'])[:, :, 0]
    objectives = {name: evaluate_scores(scores, batch, action_ids, objective=name,
                                      quantization=controller.QUANTIZATION)
                  for name in dict.fromkeys(('terminal', 'ns2', objective))}
    selected = objectives[objective]
    return {'metrics_schema': VERSION, 'metric_objective': objective,
            'objective_policy_ce': selected['policy_ce'],
            'objective_mean_best_known_regret': selected['mean_best_known_regret'],
            'objective_prediction_mse': selected['prediction_mse'],
            'objective_informative_accuracy': selected['informative_accuracy'],
            'objective_metrics': objectives}


def selection_metric(name=None):
    name = 'objective_policy_ce' if name is None else name
    if name not in SELECTION_METRICS:
        raise ValueError('training objective/selection')
    return name
