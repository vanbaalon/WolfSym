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

## Calibration results

Implementation checkpoint: `73aa8e4`. The frozen TRAIN estimate uses **5,043
selected-action observations**, including six right-censored lower bounds.
All eleven operation medians have the predeclared support and identified
medians, so none uses the sparse-operation fallback in this fit. The global
estimate is about **0.312 milliseconds**. It is a median under the declared
ancestry weighting, not an operation deadline or quantile bound.

The 1,180 held selected-action observations contain no censored costs. Thus this
cohort can assess ordinary calibration but cannot establish held tail coverage.

| Frozen cost setting | Held log2-time MAE | Held log2-time bias |
|---|---|---|
| Floor / suppressed cost penalty | 19.0197 | -19.0197 |
| Global median | 1.7645 | -0.6666 |
| Per-operation median | 1.5653 | -0.7446 |

Per-operation costs reduce ancestry-balanced log2-time MAE by about 11.3% versus
the global baseline, while retaining a negative bias. These are historical
teacher-timer observations, not fresh operation benchmarks. Operation, size and
component slices are retained in the raw report. No confidence/tail calibration
or conditional learned-cost advantage is claimed.

Nine exported checkpoints preserve the three selected policy seeds. Policy and
stop predictions remain unchanged, as do the dedicated `semantic.w` weights;
the shared input projection's cost column changes, so auxiliary semantic
embeddings are not asserted invariant. Floor-control weights are identical to
the selected reference. NumPy/native prediction checks pass. The
same data view and candidate catalogue are used throughout; no policy optimizer
updates or new native builds are involved.

## Timed result and decision

The [frozen cost receipt](../reports/round10_costs.json) contains all five
predeclared paired comparisons. Across 100 reused development inputs, three
policy seeds, one timing block and four interleaved arms, **2,400 returned paths
replay**. All learned arms use reserve four and the same checked-admission reuse.
Maximum observed supervisor overrun was about 2.21 milliseconds, not a hard
real-time bound. There are no reported verification or controller-failure events.

| Comparison | Allowance | Wins / ties / losses | Paired ancestry interval |
|---|---|---|---|
| Per-operation versus floor | 0.1 s | 5 / 287 / 8 | [-0.00086, 0.00090] |
| Per-operation versus floor | 1 s | 4 / 287 / 9 | [-0.00490, 0.00763] |
| Per-operation versus global | 0.1 s | 4 / 288 / 8 | [-0.00064, 0.00089] |
| Per-operation versus global | 1 s | 4 / 290 / 6 | [-0.00445, 0.00788] |
| Global versus floor | 0.1 s | 2 / 296 / 2 | [-0.00025, 0.00015] |
| Global versus floor | 1 s | 1 / 295 / 4 | [-0.00078, 0.00003] |

These normalized LeafCount intervals use seven repeatedly inspected development
components. They are not independent confirmation or NS-2 target-attainment
evidence. Better selected-action timing calibration did **not** establish better
equal-time search. Retain the selected floor-cost reference. The high tie counts
describe endpoint outcomes; they do not establish identical queue order or a
causal explanation for the absence of a measured quality gain.

Three legacy supervisor identity snapshots (one in each learned arm) carry the
old `no_model_requested` placeholder because no worker observation arrived.
Their raw artifacts remain unchanged. They are not observed controller failures.
Future envelopes now expose `worker_observation_available` and distinguish
`worker_result_unavailable` from an actual absent model request. Comparison
telemetry uses the reported controller-failure stage rather than this identity
placeholder. A zero-budget test protects the distinction. The timed deadline
and comparison sources are archived separately from this subsequent metadata
correction.

Final module checks pass **644 ON** and **530 / 114 optional skips OFF**. No
native C++, native build, sanitizer or wheel changes were made. Qualification
uses the existing fixed-parent round-seven package. Moving-parent and fresh-wheel
checks remain open. Implementation checkpoints are `73aa8e4` and `1d6657a`;
the completion commit also records the supervisor metadata correction.

## Next controlled change

Proceed to the missing objective decomposition, with a separately versioned
checkpoint contract:

1. Derive terminal ratio and remaining steps from the **same** checked path and
   declared horizon, including the selected action. The existing root teacher's
   `steps` field accompanies its smallest-leaf endpoint; it must not be combined
   blindly with a potentially different work-minimizing `ns2_benefit` witness.
   Existing finite-horizon graph labels already retain a joint witness.
2. Fit a bounded pair of scheduler heads while freezing the selected policy.
   Preserve unknown-action masks and best-known/censoring semantics. Use the
   existing TRAIN graph; no new corpus mixture is needed for this isolated test.
3. Specify and test `source_ratio*terminal_ratio + 0.01*(prefix+remaining_steps)`
   plus the separately declared cost term. Test growth, varying source/root
   sizes and the selected-action convention. Keep the legacy score available.
4. Add compatible native inference only after NumPy objective/feature fixtures
   pass; then compare scores at equal total time with the same data and models.
   Policy training, dynamic refresh and conditional cost changes are separate
   controls. Promotion and independent confirmation remain gated.

## Reproduction

With a fresh output directory for new observations:

```sh
export MLX_ENABLE_TF32=0
export PYTHONPATH=".build/packages/round7/on:wolf_neural_module/src:.build/legacy/build-neural-priorities-dependencies"
wolf_neural_module/local/venv/bin/python wolf_neural_module/scripts/controller_campaign.py cost-fit --dataset wolf_neural_module/local/round7-data-controls-v1/views/failure --models wolf_neural_module/local/round7-data-controls-v1/failure/models/fit --output wolf_neural_module/local/round10-cost-controls-repeat-v1 --seconds 900
wolf_neural_module/local/venv/bin/python wolf_neural_module/scripts/controller_campaign.py cost-compare --models wolf_neural_module/local/round10-cost-controls-repeat-v1 --output wolf_neural_module/local/round10-cost-comparison-repeat-v1 --blocks 1 --budgets 0.1 1 --seconds 1800
```

The existing receipt writer accepts `--round 10` and refuses to overwrite the
frozen receipt. Historical timing observations use their archived source hashes;
a fresh run under the metadata-corrected wrapper has a new source identity.
