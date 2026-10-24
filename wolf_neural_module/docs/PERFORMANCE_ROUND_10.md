# Round ten: isolate selected-action cost calibration

Keep the selected round-seven policy checkpoints, original 1,147-panel view,
same 100 development roots, native runtime 0.3.2, queue score, reserve-four and
checked-admission settings. No new corpus mixture, policy training or native
implementation change belongs in this experiment. Round-eight's negative
mixture result and round-nine's acquisition pilot remain separate evidence.

## Why a queue-constant edit is insufficient

The existing NS-2 prediction is `benefit = 1 - min(terminal_ratio + 0.01*steps)`,
where steps includes the selected action. Native lazy priority currently uses

```text
source_ratio * (1 - clip(benefit, 0, 1))
+ 0.01 * (depth + 1)
+ 0.1 * predicted_selected_action_seconds / remaining_time_at_proposal
```

That head does not expose terminal ratio and remaining steps separately. For
example, terminal ratio 0.58 / two steps and 0.55 / five steps both give 0.60.
At source/root ratio two, their correctly normalized remaining size-plus-work
costs are 1.18 and 1.15, respectively. The frozen head cannot distinguish them.
Removing a selected-action constant does not recover the missing decomposition.
Keep the score fixed here; a full objective correction requires separate,
same-witness terminal and step targets and a compatible checkpoint contract.

## Frozen-policy cost control

First establish the simple cost baseline that a learned cost model must beat.
Fit an ancestry-balanced, weighted product-limit median to TRAIN selected-action
timers. Right-censored observations stay lower bounds. The median is explicitly
unidentified if survival never reaches one half; a global unidentified median
blocks export. Sparse operations (fewer than eight observations or two ancestry
groups) and operations with unidentified medians use the identified global
median. These thresholds are specified before reading held timing tensors.

Balance ancestry components, then panels, then selected actions within a panel.
Include known first-action timers even if the subsequent continuation is
censored. Exclude graph-intermediate edge timings and unresolved durations that
could include later checking/continuation work. Do not use value-label masks as
cost-label masks. Report missing timing coverage.

The target is **fresh-native-session selected-action wall time**, as recorded by
the sibling teacher. A new session does not guarantee cold shared-kernel caches.
Independent endpoint admission, proposal/feature work, IPC and loading are not
part of this prediction. They remain inside the timed solver allowance. Timers
from historical teacher runs are calibration observations, not fresh current-host
timing measurements. Coefficient-bit and cache-status calibration slices remain
unavailable in this initial receipt; operation, size and ancestry slices are
reported explicitly.

Export three cost settings with policy, stop and semantic weights unchanged:

1. Floor: the selected reference's `log2_seconds = -30`.
2. Global: the TRAIN product-limit median.
3. Per-operation: the supported operation median, with explicit global fallback.

The floor setting deliberately suppresses the time penalty. Its large timing
error is expected and is not evidence that calibrated costs improve search.
The meaningful calibration baseline is the global estimate; the floor remains
the selected runtime control until an equal-time comparison supports a change.

Operation one-hot columns encode these baselines in the existing linear cost
head. The three distinct policy seeds remain distinct; the cost statistic is
fit once, not three independently learned predictors. Pin the TRAIN estimate
before reading validation tensors. Require NumPy/native prediction parity and
bit-identical policy/stop predictions. Do not change defaults.

## Frozen evaluation

Report uncensored log2-time MAE and bias, censored lower-bound violations, and
operation/size/ancestry slices. No exact error is assigned to a censored target.
Then run one randomized interleaved timing block on all 100 reused development
roots, seeds 0/1/2, allowances 0.1 and 1 second. Four arms: deterministic B2,
floor cost, global cost and per-operation cost. All learned arms use reserve four
and the same checked-evidence reuse. All returned paths must replay.

Predeclare paired comparisons: per-operation versus floor, per-operation versus
global, global versus floor, and floor/per-operation versus B2. This is a
development experiment over seven reused ancestry groups, not independent
confirmation. Better timing calibration alone does not justify replacing the
floor setting; require end-to-end evidence and retain negative results.

This implements a cost-baseline control within P3, not its full acceptance gate.
Conditional learned costs, decomposition heads, end-to-end admission-cost
targets, uncertainty calibration, dynamic priority refresh and independent
held-group confirmation remain separate work.
