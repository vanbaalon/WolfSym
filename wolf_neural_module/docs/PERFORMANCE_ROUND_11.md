# Round eleven: joint-witness scheduling heads

Round ten improved selected-action timing calibration without a clear timed
search gain. Keep the round-seven policy, floor-cost prediction, data mixture,
checked admission, reserve four and public defaults fixed. This round implements
the missing objective decomposition from P3 of the literature/code audit.

## Contract fixed before fitting

For each executed candidate and horizon H in 1..8, choose the best **observed**
checked continuation minimizing terminal LeafCount / source LeafCount plus
0.01 per action. Both targets come from that single witness; the selected action
counts toward H and remaining steps. Missing actions remain unknown. Stopping
after the selected action is feasible, including when it grows the expression.
These targets are feasible observations, never global minima or certificates.

Use the selected 1,147-panel TRAIN view and unchanged 100 development roots.
Pin the read-only garden snapshot's edge identities and costs. Reuse existing
feature artifacts; store only derived labels and witness receipts. Inherit all
ancestry partitions. No new external expressions or frozen tests are opened.

A separately versioned, non-executable scheduler checkpoint is bound to one
frozen parent policy ID. A small conditional linear predictor consumes the
existing 413 arithmetic features and H/8. It predicts terminal ratio and steps/8.
Typed operation, inner-operation and coefficient interactions condition both
outputs. This is an isolated scheduler experiment, not a new policy encoder.

Fit seeds 0, 1, 2 with float32 AdamW (3e-4, weight decay 0.01), batch 256, at
most 20 epochs, early stopping after three unimproved validation epochs.
Sample ancestry components uniformly, then panels and horizons uniformly.
Select on ancestry-balanced joint squared error; report each head separately,
horizon slices and TRAIN-fitted constant/horizon controls. Save optimizer, RNG
and sampler state for exact interrupted resume. MLX working set stays at 24 GiB.

At runtime H = min(8, remaining configured search depth). Do not combine a
terminal prediction for one horizon with steps clipped to a different horizon.
Clip terminal ratio to [0,16] and steps to [1,H] as numerical guards; allow
temporary growth. Reject non-finite predictions. The explicit new queue score is

```text
source_leaf_count / root_leaf_count * predicted_terminal_ratio
+ 0.01 * (prefix_depth + predicted_remaining_steps)
+ 0.1 * predicted_selected_action_seconds / remaining_seconds_at_proposal
```

Quantize queue scores at 1e-6, nearest ties-even, then use action ID ties. This
is a scheduling heuristic, not an admissible bound or reason to prune. Preserve
policy ranking/abstention, bounded queue, baseline reserve and all checks.
Dynamic priority refresh, admission-cost prediction, policy updates and new
corpus mixtures are separate experiments.

## Controls and gates

First verify NumPy labels, witness accounting, feature conditioning, finite
gradients, safe checkpoints and exact resume. Add native inference only after
that contract passes. Require NumPy/native parity, native-only ON/OFF and
sanitizer checks, and unchanged default fixed-work B2 traces.

Compare three arms at equal total request time: selected reference without the
sidecar, compute-matched legacy scoring (evaluate the sidecar but discard its
predictions), and decomposed scoring. Use the same frozen policy seeds, 100
reused development roots, one randomized interleaved timing block and 0.1 / 1 s
allowances. Prewarm separately; include inference, IPC and admission inside each
allowance. Replay every selected path. Report per-seed and ancestry-clustered
paired intervals and retain negative results. Do not change defaults based on
offline regression alone. Independent held-component confirmation, moving-parent
qualification and production promotion remain open.

## Implementation and offline observations

Implementation checkpoints: `05fe538` and `6abb7be`. Native runtime 0.3.3 adds
the optional sidecar; it resets whenever the installed base policy changes.
The isolated worker validates the parent checkpoint ID and exposes its score
mode explicitly. Existing controller checkpoint schemas and outputs keep their
original meaning. A missing sidecar retains legacy scoring.

The pinned view contains **63,688 TRAIN** and **9,440 development** observed
action/horizon targets from the original 1,147 / 100 panels. The eight horizon
variants are correlated labels, not new examples or independent families.
Unknown candidates stay masked. TRAIN has 31,284 multi-step observations;
development has 6,952. Every admitted graph node's stored independent evidence
and structural identity is checked while deriving the view. Exact graph edges
and their required modular-check statuses are retained. No new garden edges or
external expressions were collected in this round.

The 16,590-parameter scheduler fits stop after 144 / 324 / 180 updates, selecting
epochs 1 / 6 / 2 for seeds 0 / 1 / 2. They do not update any base-policy weight.
Selection uses the declared ancestry-balanced joint MSE, not a timed result.

| Predictor | Development joint MSE | Terminal-ratio MAE | Remaining-step MAE |
|---|---:|---:|---:|
| TRAIN global-mean control | 66.6015 | 1.7233 | 0.8900 |
| TRAIN horizon-mean control | 66.4665 | 1.7224 | 0.7847 |
| Scheduler seed 0 | 66.2283 | 1.7345 | 0.8485 |
| Scheduler seed 1 | 65.9822 | 1.7509 | 0.8117 |
| Scheduler seed 2 | 66.0993 | 1.7491 | 0.8214 |

This is mixed evidence. Joint error slightly improves over the constant controls,
but terminal-ratio absolute error worsens relative to the initialized predictor
and both constant controls. Remaining-step MAE also fails to beat the
horizon-mean control in every seed.
The raw ratio tail reaches 141.13 in TRAIN and 371.32 in development: 346 / 59
observations exceed the predeclared runtime ratio guard of 16. These targets are
retained and disclosed; clipping predictions is not a confidence statement.
Rare large outputs can dominate MSE. Any robust or transformed-target fit must
be a new pinned experiment rather than a revision of these observations.

The witness minimizes the local source-normalized teacher objective. Its
terminal/work pair need not minimize the root-normalized objective at every
later source/root ratio. The score is consistent about its units, but that does
not make its predictions admissible or its search optimal.

## Qualification

On the frozen `04c1f1d` parent plus the previously qualified adapter:

- **654 module tests ON**, **537 / 117 optional skips OFF**.
- **89 CTest ON / 74 OFF**.
- Native ASan/UBSan and TSan each pass **475 assertions / 15 cases**.
- Nine default B2 fixed-work smoke traces match the prior qualified package.
- Native-only linkage retains dynamic FLINT and excludes Python, nanobind and
  MLX. No sanitizer suppressions were added.

The new tests cover same-witness targets, growth, horizon conditioning, unknown
masks, unit conversion, safe parent-bound checkpoints, exact interrupted resume,
NumPy/MLX/native parity and checked isolated-worker replay. Moving-parent and
fresh-wheel gates remain open.

## Timed result and decision

The [frozen receipt](../reports/round11_scheduler.json) records **1,800 replayed
returned paths**: 100 development roots, three policy seeds, three interleaved
arms, two allowances and one timing block. All arms share the configured bounds
(including 512 actions and depth eight), reserve four and checked-admission
reuse. These are repeatedly inspected development inputs in seven ancestry
components. The intervals are descriptive diagnostics, not independent evidence
of generalization.

Positive differences favor the first arm; intervals use root-normalized
LeafCount differences, balanced across ancestry components.

| Comparison | Allowance | Wins / ties / losses | Paired ancestry interval |
|---|---|---|---|
| Decomposed versus compute-matched legacy | 0.1 s | 33 / 137 / 130 | [-0.09553, -0.00928] |
| Decomposed versus compute-matched legacy | 1 s | 38 / 166 / 96 | [-0.03373, 0.00321] |
| Compute-matched legacy versus reference | 0.1 s | 4 / 280 / 16 | [-0.00150, -0.00036] |
| Compute-matched legacy versus reference | 1 s | 1 / 297 / 2 | [-0.000007, 0] |
| Decomposed versus reference | 0.1 s | 33 / 136 / 131 | [-0.09643, -0.00997] |
| Decomposed versus reference | 1 s | 38 / 166 / 96 | [-0.03374, 0.00320] |

The decomposed score loses more often in every seed. Its short-budget interval
against the control with the same sidecar computation is negative. The small
offline MSE gain does not translate into useful scheduling. **Reject promotion;
retain the round-seven floor-cost reference.** The new API remains explicit
research functionality, disabled by default.

Extra inference also matters. Among completed 0.1-second workers, mean measured
network time is 5.16 ms for the reference and 9.78 ms for compute-matched legacy;
mean controller calls are 24.06 and 20.32. These conditional observations reflect
the existing amortization gate and different amounts of completed search. They
are not a pure per-call overhead estimate. The sidecar control evaluates the
same predictor at each guidance call; it does not force identical numbers of
calls across timed runs.

All three selected checkpoints pass NumPy/native parity across every development
action and trained horizon; maximum absolute difference is 1.20e-6. There are no
reported verification or controller-failure events. Each arm has one request
without any worker observation. Five workers in total miss completion at 0.1 s
(one reference, one compute-matched, three decomposed); checked supervisor
incumbents remain available. Every 1-second worker completes. Maximum observed
supervisor overrun is about 1.99 ms, not a real-time guarantee.

## Next priority

The [25 October case analysis](NEURAL_CASE_ANALYSIS_2026-10-25.md) refines this
follow-up into screening gates. It identifies preserved large-expression wins,
wrong-subtree choices, missed rational continuations and budget reversals, and
measures TRAIN loss domination. Use those gates before another full campaign.

Keep the current policy and this negative control frozen. Before another timed
candidate or architecture expansion:

1. Audit TRAIN errors by action, horizon, root/source ratio and graph coverage.
   Separate large witnessed outputs from unresolved continuation alternatives.
   Check which proposed actions actually reverse ordering at a frontier; a
   better global regression score is insufficient.
2. Specify a cheap horizon/operation scheduler control, and a robust bounded
   terminal/work training loss matched to the runtime score. Declare any target
   transform, clipping and new selection metric before fitting. Require useful
   head accuracy against the horizon baseline and useful queue ordering on TRAIN
   fixtures before another three-seed timing campaign.
3. Measure and reduce sidecar per-call overhead independently of scoring, using
   fixed feature panels. Keep explicit matched-computation controls. Do not
   scale the encoder or corpus to compensate for this failed score.

Root-ratio-conditioned witness selection, budget-bucket priority refresh and
admission-cost prediction remain distinct P3 experiments. Broader TRAIN ancestry
and independent held-component confirmation remain necessary for promotion.

## Reproduction

Use fresh output directories for any changed source or configuration. Existing
artifacts are immutable observations.

```sh
export MLX_ENABLE_TF32=0
export PYTHONPATH=".build/packages/round11/on:wolf_neural_module/src:.build/legacy/build-neural-priorities-dependencies"
wolf_neural_module/local/venv/bin/python wolf_neural_module/scripts/scheduler_campaign.py prepare --dataset wolf_neural_module/local/round7-data-controls-v1/views/failure --output wolf_neural_module/local/round11-repeat-v1/data --seconds 1800
wolf_neural_module/local/venv/bin/python wolf_neural_module/scripts/scheduler_campaign.py fit --dataset wolf_neural_module/local/round11-repeat-v1/data --models wolf_neural_module/local/round7-data-controls-v1/failure/models/fit --output wolf_neural_module/local/round11-repeat-v1/models --seconds 1800
wolf_neural_module/local/venv/bin/python wolf_neural_module/scripts/scheduler_campaign.py compare --dataset wolf_neural_module/local/round7-data-controls-v1/views/failure --models wolf_neural_module/local/round7-data-controls-v1/failure/models/fit --schedulers wolf_neural_module/local/round11-repeat-v1/models --output wolf_neural_module/local/round11-repeat-comparison-v1 --seconds 1800
```

The original garden snapshot may acquire edges later. A changed snapshot creates
a new label identity; resuming a mismatched output directory is rejected.
