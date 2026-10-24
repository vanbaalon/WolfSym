# Round five: improve checked simplification per second

Staged 24 October 2026. This is an execution order, not a running background
campaign. NS-2 v2.1 and its existing gates still govern scope and promotion.
The machine-readable queue is [performance_round5.json](../configs/performance_round5.json).

## Starting evidence

The qualified round-four comparison has 146 wins, 355 ties and 99 losses
against B2 across 100 development inputs, three model seeds and two budgets.
Its ancestry-clustered interval includes zero, with only seven held ancestry
components. There is a learning signal against older and untrained models,
but no established advantage over B2.

At 0.1 seconds the result is 98 / 155 / 47; at 1 second it is 48 / 200 / 52.
Investigate both losses and the reduction in wins at the longer allowance.
More attempted transformations alone do not establish useful exploration.

The old `round4_loss_analysis.json` covers 12 observations from a superseded
comparison, not the 99 losses in the qualified resident-v2 run. Its suggestion
that collection/quotient continuations cause losses is a hypothesis. The TRAIN
feature probe found five identical-feature pairs with no conflicting labels;
this does not rule out approximate aliasing or insufficient representations.

## P0 — Attribute failures before fitting more models

Use the pinned resident-v2 comparison and current graph view. Replay both
selected paths for all 99 loss observations, retaining checked trace hashes.
Publish counts by budget, ancestry, LeafCount stratum, operation and loss size.
Include unfinished-worker and verification time, successful consultations,
attempts, distinct children, no-op fraction, candidate truncation and depth.
Mark unavailable worker telemetry as missing rather than zero.

Separate observed symptoms from causes. Test candidate coverage, action ranking,
frontier ordering, stop/abstention decisions, predicted operation time and
endpoint-check deadlines through controlled reruns. A path absent from the
configured action catalogue cannot be repaired by reranking that catalogue.
Replay an offline known path only as a headroom diagnostic; count its discovery
cost separately and make no deployable speed claim.

Use validation paths for diagnosis and reporting only. Obtain training examples
from independent TRAIN searches. Fix the inventory runner's historical causal
text before publishing a refreshed analysis.

**Exit:** every qualified loss has a checked path inventory and an attribution
status, including unresolved cases; TRAIN reproductions support each proposed
implementation fix. Archive the older analysis rather than replacing its receipt.

## P1 — Beat cheap controls with the existing scheduler

Keep the v3 catalogue, proposal bounds, checks and native lazy pending queue
fixed. Add an operation-only prior estimated from executed, feasible TRAIN
continuations, with no expression features. Compare it with revised B2,
the pinned learned model, and the existing untrained control. Also run the
historical B2 profile as a separately named reference.

Test a scheduler that reserves 25% of action selections for deterministic B2
ordering, sharing the same query-local graph/cache. The other selections use
learned priority. Charge all work to one allowance. This explores protection
against starvation; it does not guarantee the full-budget B2 result.

For attribution, hold weights fixed and vary one of: learned ordering,
predicted operation cost, or learned stopping/abstention. Use a TRAIN-fitted
constant cost for the cost control. Keep mandatory domain/equality checks fixed.
The current generic ablation runner changes several defaults relative to the
round-four model; extend it with an explicit common configuration first.

**Exit:** an identical-action, equal-time table distinguishes useful learned
decisions from cheap operation preferences and scheduler effects. Fix a measured
starvation or accounting defect before scaling data or capacity.

## P2 — Align the objective with search performance

First keep the conditional width-zero controller and 413-feature contract.
Use the same data, sampler, seeds 0/1/2, optimizer and update schedule for:

| Arm | Change from round-four training |
|---|---|
| Control | Near-best credit, NS-2 terminal-plus-work target, full heads |
| Advantage | Predict benefit relative to a checked deterministic reference |
| Policy only | Remove auxiliary loss coupling; retain near-best action credit |

Audit `reference_known` coverage before using the advantage arm. The existing
reference is the first root-factor observation, not a matched B2 solve. Either
name that control accurately or build checked B2 references on TRAIN and record
their budgets. Do not call root-factor advantage B2 advantage.

Unexecuted/infeasible continuations remain masked; observed failures/timeouts
retain censoring. Keep near-equivalent useful actions eligible. For causal loss
comparisons, enforce a common update count in the runner and retain final
matched-update checkpoints alongside validation-selected checkpoints.

**Exit:** loss/ranking improvements survive equal-time search against B2 and
the operation prior. Report results for every arm and seed, including failures.
Do not choose a larger network from validation cross-entropy alone.

## P3 — Spend teachers on decisions the student gets wrong

Use the best validated P2 configuration to mine TRAIN ranking errors and
visited intermediate states. Keep approximately 70% of teacher CPU work on
the broad original mixture and 30% on failures/uncertainty; measure actual
CPU allocation rather than assuming the job-count ratio achieves it.

Prefer feasible paths missed by greedy search, variable/target choices,
quotient/collection interactions and temporary growth. Only eight of 400
current TRAIN roots have a best-observed path that grows temporarily. Start
with 100 reviewed TRAIN examples across at least ten existing or independently
reviewed mechanisms before expanding the new tranche. Report shortages.

Reuse intermediate states and transpositions as additional decisions. Back up
best-known endpoint cost plus 0.01 per action, counting the selected action.
Remove cycles/redundant detours for supervised path targets while preserving
the raw trace. Neither graph coverage nor a bounded shortest path proves a
global optimum. Exact edge checks, independent endpoint checks and the
deterministic 5% modular sample remain required.

**Exit:** frozen old/new TRAIN mixtures, a fully checked teacher shard,
measured marginal useful decisions per CPU-hour, and an unchanged validation
panel. Retraining must improve equal-time search over the P2 control.

## P4 — Broaden mechanisms; change representation when diagnosed

Design and freeze new development ancestry assignments before teacher/model
selection. Work toward the outstanding 424 TRAIN seeds, eight TRAIN recipes
and 23 held ancestry groups, with review of genuine mechanism independence.
Renamings and parameter changes do not create independent families. Preserve
existing assignments and frozen tests. Balance the three documented size
strata and retain small inputs as separately reported diagnostics.

The cheapest first source is original rational computation generators plus
checked transformations and TRAIN failures. Converted notebooks can reveal
structural motifs and supply resolved evaluation-only examples; copied notebook
expressions, answers and derived states do not enter training. Resolve bounded
converter captures with the converter owner; do not execute source notebooks.

If P0/P2 TRAIN probes show variable/target confusion or failure to fit informative
panels, test designated-variable and numerator/denominator relational features.
Then compare widths 0 and 32 under the same training budget. A DAG encoder or
ns-s attention experiment follows only if the cheap controls expose a remaining
representation limitation. Preserve symbol-renaming/permutation invariance,
typed actions and explicit domain conditions for eventual antiderivatives;
integration rules remain outside this sprint.

**Exit:** a reviewed coverage ledger; conditional representation experiments
have a specific TRAIN diagnosis, golden features and NumPy/MLX/native parity.

## P5 — Confirm and qualify the selected system

Use shared total wall allowances, a common action catalogue and fresh query
caches. Report resident-v2 and cold-start runs separately; charge IPC and
independent admission to the solve allowance. Checkpoint loading/prewarming
remains explicit. Do not pool the 0.1- and 1-second endpoints into the only
statistical conclusion: primary endpoint is 0.1 seconds, with 1 second as a
required regression check. This choice is retrospective development planning,
not a preregistered frozen-test result.

Report normalized checked LeafCount, hard-form attainment where applicable,
anytime area, time to B2 quality with censoring, loss severity, guidance cost,
unfinished workers and overruns. Cluster paired uncertainty by ancestry/seed
family; the three model seeds are not three independent expression families.
Require a positive paired interval against B2 and the cheap prior on broader
held ancestry coverage, plus all existing NS-2 thresholds and soundness gates.
The small current panel is for selection/diagnosis, not a generalization claim.

Before production integration, qualify ON/OFF wheels and the moving parent,
finish the learned parent strategy adapter, and pass no-model regression and
native sanitizer checks. Use `.build/native/` for new build trees. Frozen tests
open only after development choices and headline criteria are fixed. Negative
results trigger the existing NS-2 pivot decision, not automatic model scaling.

## Start and checkpoints

From the repository root:

```sh
python3 wolf_neural_module/scripts/stage_performance_round.py
```

This standard-library preflight verifies pinned receipts, data manifests,
checkpoints, the qualified relocated binary and resident protocol. It writes
`local/round5-performance-v1/staging.json`, including the P0 inventory command
and its limitations. It does not execute queued jobs, train, open frozen
expression shards or promote a model.

Execution order is P0 → P1 → P2 → P3 → P5, with P4 coverage design alongside
P0 and representation experiments conditional on P0/P2. Use eight CPU workers,
one FLINT thread per worker, a 24 GiB MLX limit, 3,500-second resumable jobs and
checkpoints at least every five minutes. Each stage ends with configuration,
source/binary/data hashes, tests, a comparison table and an explicit decision.

## First execution checkpoint

The new `scripts/performance_campaign.py` implements the qualified inventory,
TRAIN-only operation prior, frozen constant/floor-cost controls and resident
comparisons. It uses the relocated qualified runtime; parent sources and the
original trained checkpoints are unchanged. The authoritative control results
are in [round5_performance.json](../reports/round5_performance.json).

All 198 selected paths from the 99 qualified losses replayed successfully.
Recorded termination limits remain symptoms, not causal explanations. In these
loss observations, guided search produced fewer distinct children and more
identity results than B2. Full variable/candidate/frontier attribution is open.

The operation prior uses only operation tags, with equal ancestry weight and
within-panel aggregation. It reads 1,147 TRAIN panels in 16 ancestry groups;
validation tensors are never opened for fitting. Unexecuted benefits and
censored times are excluded separately. Its three comparison slots use the
same deterministic checkpoint, rather than three independent fitted models.
It scored 77 wins / 177 ties / 346 losses against B2. The existing learned
model scored 348 / 177 / 75 against this prior; this supports retaining
expression-dependent ranking, not promotion over B2.

Frozen cost-head edits preserve benefit and stop predictions. At 0.1 seconds,
constant-cost scored 92 / 161 / 47 against fresh B2; floor-cost scored
88 / 168 / 44. Floor-cost versus the qualified original learned model scored
38 / 238 / 24, with a small positive ancestry-clustered development interval.
These sequential-run comparisons do not remove timing noise. At 1 second,
floor-cost scored 51 / 209 / 40 against fresh B2, with an interval including
zero, and 22 / 271 / 7 against the original learned model, with a small
positive paired interval. Retain this variant as a candidate for matched P2
objective controls. It is not a reliable B2 win or a frozen generalization
result. No default or production model changes follow from this checkpoint.

Qualification passed 585 module tests ON and 486 tests / 99 optional skips
OFF, with full float32 enabled. Both selected-path replay and native inference
parity pass. Seven primary-budget floor-control workers did not finish;
their checked incumbents remain admitted and the overruns are reported.
The deterministic ordering reserve, full loss attribution, matched objective
training and wider ancestry coverage remain open.

Run commands with the qualified environment from `local/round5-performance-v1/staging.json`:

```sh
wolf_neural_module/local/venv/bin/python wolf_neural_module/scripts/performance_campaign.py prior
wolf_neural_module/local/venv/bin/python wolf_neural_module/scripts/performance_campaign.py cost-controls
wolf_neural_module/local/venv/bin/python wolf_neural_module/scripts/performance_campaign.py compare-prior
```

`compare-constant` and `compare-floor` accept `--budgets` and `--output` for
separate diagnostic endpoints. Keep existing model directories frozen; use the
stored source snapshots and checksums when reviewing their historical runs.
