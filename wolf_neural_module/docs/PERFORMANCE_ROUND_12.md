# Round twelve: test decision headroom before fitting

The [case analysis](NEURAL_CASE_ANALYSIS_2026-10-25.md) showed repeatable
factor/collect/Horner successes alongside wrong-subtree choices, missed rational
continuations and budget reversals. Round eleven's global scheduler damaged
existing strengths. This round implements the first two revised gates: diagnose
analogous TRAIN decisions and measure whether better ordering can help the same
runtime. No selected-policy weights, native C++, queue score or public defaults
change. A subsequent small capacity probe tests the existing features without
exporting a runtime checkpoint.

## Frozen scope

Configuration: [performance_round12.json](../configs/performance_round12.json).
Implementation checkpoint: `8c2c43b`. Reuse native 0.3.3 on the qualified frozen
parent plus adapter, the selected round-seven seed-zero floor-cost policy, and
the original TRAIN view. No held input is consulted by this pilot.

Select four distinct structural inputs per existing TRAIN ancestry component:
smallest, largest, median and the first remaining stable case ID. Selection uses
only input sizes and identities. Repeated feature panels and alternative stored
guard sets do not count as different input expressions. The sample contains
64 roots from 16 components, including 15 inputs above 1,000 leaves.

For each root, find the smallest checked endpoint in its existing finite graph
within eight actions, breaking equal-cost paths by shortest discovery path and
stable edge order. Preserve the graph snapshot identity. This is conditional
graph headroom, not an optimum certificate or new teacher discovery.

Replay the path against the live catalogue using **visible input conditions**,
without granting additional stored construction assumptions. Require exact
operations, independent guarded endpoint checks and ordinary public-trace replay.
Check the runtime's DAG-node growth bound, rather than substituting LeafCount
for that bound. Archive the fresh root action catalogue for diagnosis.

All 64 roots qualify under these checks; 50 have a smaller witnessed endpoint.
Fourteen graphs have no observed improving path. Among the improving paths,
24 use one action, 14 use two, nine use three, two use four and one uses five.
Qualification took about nine seconds on this host; it is outside the solver
allowance and is not a deployable performance measurement.

## Runtime controls

Run one randomized interleaved block at 0.1 and 1 second. All arms share the
existing bounds: 128 expanded states, 512 attempted actions, depth eight,
eight candidate targets and eight subset proposals. Learned arms retain
period-four protected baseline ordering and checked-admission reuse.

1. B2.
2. Frozen selected policy.
3. Same policy, decoding the checked path hints but ignoring their priorities.
4. Same policy with native oracle priority hints.
5. Same policy with bounded decision logging, solely for diagnostic comparison.

This gives 640 requests. The first four arms are untraced. The fifth measures
instrumentation effects separately; its outcomes are not substituted for the
untraced policy results. Log omissions and worker deadline tails remain censored.
Absence from a partial log is never labeled mathematical failure or bad action.

Hints are bounded CBOR data tied to the root and resource contract. Loading,
decoding, checking, inference, IPC and admission consume the request allowance.
Oracle discovery and qualification are offline. Hints only reorder actions that
the native generator actually proposes. They cannot execute arbitrary rules,
bypass domain checks, certify equality, or start a fresh time allowance. Every
request creates a fresh native session, so hints do not leak to later requests.

The decode-only control isolates hint setup from useful ordering. It does not
equalize every native hint-matching instruction. Protected baseline selections,
eager child proposal expansion and all normal runtime limits stay active; this
is an oracle control over the deployed search, not an ideal graph walker.

## Diagnosis and decisions

For each witnessed action, distinguish observed proposal, execution, result,
unexpanded source and unknown log tail. Compare the first actual root attempt
with the first witnessed action by operation, target, variable and term subset.
Report attempt-to-result events consuming at least one quarter of the request
allowance; these durations include native checking and are not pure algebra
timers. They must not be added to overlapping timer fields.

Report oracle versus frozen policy, oracle versus decode-only, decode-only versus
policy, policy versus B2, and traced versus untraced policy. Group summaries by
TRAIN ancestry and input size. Keep exact per-root outcomes and all selected
paths. Positive oracle results establish information-conditioned headroom only.
They do not show that a learnable model can recover it or that an improvement
generalizes.

If headroom is absent, prioritize catalogue coverage, expensive primitives or
search overhead. If headroom exists but useful actions are deferred, build the
narrow target-aware continuation task using these TRAIN decisions. The next fit
still must pass the small memorization, inner-TRAIN component transfer and
preserved-success gates. Do not automatically progress from oracle gain to a
full held-development campaign.

## Reproduction

Use new output paths when configuration, source, graph snapshot or binary changes:

```sh
export MLX_ENABLE_TF32=0
export PYTHONPATH=".build/packages/round11/on:wolf_neural_module/src:.build/legacy/build-neural-priorities-dependencies"
wolf_neural_module/local/venv/bin/python wolf_neural_module/scripts/decision_pilot.py prepare --output wolf_neural_module/local/round12-repeat-v1/prepared --seconds 1800
wolf_neural_module/local/venv/bin/python wolf_neural_module/scripts/decision_pilot.py run --prepared wolf_neural_module/local/round12-repeat-v1/prepared --output wolf_neural_module/local/round12-repeat-v1/runs --seconds 1800
wolf_neural_module/local/venv/bin/python wolf_neural_module/scripts/decision_pilot.py analyze --prepared wolf_neural_module/local/round12-repeat-v1/prepared --runs wolf_neural_module/local/round12-repeat-v1/runs --output wolf_neural_module/local/round12-repeat-v1/diagnosis.json
```

## Completed screen: do not teach stale graph targets

The [frozen receipt](../reports/round12_train_headroom.json) records **640
replayed returned paths**. The selected policy beats B2 on 19 roots, ties 33
and loses 12 at 0.1 s; at 1 s the counts are 11 / 45 / 8. These are TRAIN inputs
already eligible for earlier model fitting, one policy seed and one timing
block. They do not provide independent neural-benefit evidence.

The important teacher comparison changes the next step: although 50 stored graph
paths improve their input, only **five improve the current policy's 0.1-second
endpoint and one improves its 1-second endpoint**. The deployed search already
finds stronger results than most old graph targets. Blindly using all 50 as
teacher improvements would confuse improvement over the input with improvement
over the student.

| Control | 0.1 s wins / ties / losses | 1 s wins / ties / losses |
|---|---|---|
| Oracle versus policy | 5 / 52 / 7 | 4 / 54 / 6 |
| Oracle versus hint-decoding control | 6 / 51 / 7 | 4 / 54 / 6 |
| Hint-decoding control versus policy | 0 / 62 / 2 | 0 / 64 / 0 |
| Traced policy versus policy | 0 / 54 / 10 | 0 / 63 / 1 |

Oracle-order paired ancestry intervals include zero at both budgets. Reject a
global oracle-order change. Useful local headroom still exists: the 6,695-leaf
Wronskian case `0604884eddd6` reaches **925 leaves with oracle guidance versus
1,715 under the policy and 972 under B2 at one second**. A 341-leaf posterior
case reaches 119 versus the policy's 167 at 0.1 s. These paths are conditional
examples, not evidence that a learned policy can recover the gain.

## A confirmed pre-ranking bottleneck

Three complete short-budget traces return after root expansion with **zero
attempted actions and no completed enumeration event**. Their input sizes are
1,724, 6,695 and 2,957 leaves. Native stop times are about 73–74 ms, consistent
with the existing wrapper's smaller native allowance inside a 0.1-second request.
An ordering network cannot improve a decision that is never reached.

A separate 1,383-leaf input takes about 56 ms to finish root enumeration, attempts
factoring, and receives a kernel time-budget result. It improves from 1,383 to
410 leaves at one second. This distinguishes startup latency from poor ranking
and from algebra that needs more time.

Bounded logging remains incomplete: only 13 improving-witness roots at 0.1 s and
two at 1 s have complete decision logs. The traced run itself loses quality on
ten short-budget requests. Keep these diagnostics separate from the untraced
comparisons. The report does not classify unobserved tails as failed actions.

## Small preference capacity gate: passed

After the headroom screen, form a separate fixture from newly checked untraced
B2, policy and oracle paths, plus qualified stored paths. For each observed first
action, retain its best witnessed utility `endpoint/root + 0.01*steps`; retain
unknown actions as unknown. This yields 42 informative roots in 14 existing
TRAIN components, with 68 preference pairs at a utility gap of at least 0.01.

Freeze [the probe contract](../configs/preference_probe_round12.json), then select
16 informative root panels by component round robin and stable root ID. Its
**25 preferences** span all 14 components: 20 compare different operations and
five compare different targets of the same operation.

Using the existing 413 features and conditional linear policy design, fit a
minimum-norm preference-margin correction. This is a capacity/memorization probe,
not a new trained runtime policy. The design is checked against the frozen
NumPy inference, and ordering is evaluated in float32 with the existing score
quantization and action-ID tie rule.

- Frozen policy: **17 / 25 preferences correct (68%)**.
- Capacity fit: **25 / 25 correct (100%)**, passing the declared 95% gate.
- No exact feature aliases among these pairs; difference matrix rank 23.
- Correction L2 norm about 1.79; no unsupported frames.
- No checkpoint is exported or installed. No held expressions are used.

This establishes a narrow positive result: the existing representation can
express the desired ordering on this fixture. It does not establish useful
transfer. The pooled utility also does not describe feasibility at a particular
wall-time allowance. Budget-specific labels and component-disjoint inner-TRAIN
evaluation remain required.

## Decision and next implementation

Keep the selected policy and encoder. Do not fit another full mixture to the old
graph endpoints, or treat the diagnostic correction as a candidate checkpoint.

1. **Repair time to first useful proposal.** Test incremental root/recent-target
   proposals against the complete existing catalogue, with deterministic
   exploration and unchanged mathematical checks. Measure first-proposal and
   first-attempt latency, catalogue recall and preserved TRAIN successes. Report
   deterministic search gains separately from neural gains.
2. **Build fresh relative preferences.** Retain checked B2/oracle paths that
   improve the current policy, together with its saved successes. Record actual
   root scale, prefix, remaining depth, resources and budget-feasibility status.
   Old witnesses may remain feasible evidence without being teacher improvements.
3. **Test transfer before promotion.** Fit the narrow robust/pairwise task on
   component-disjoint inner-TRAIN folds with all three seeds. Compare decision
   regret with the frozen policy and cheap controls, and preserve the saved
   successes before any full timing campaign. A larger encoder is not justified
   by this passed capacity fixture.

These priorities follow the observed failure locations; they are not an
automatic continuation of round eleven's global score experiment.

Final checks pass **666 module tests ON** and **548 / 118 optional skips OFF**.
There are no reported verification/controller failure stages in the pilot. Four
requests (one each in policy, oracle, decoding control and traced policy) have no
worker observation. Maximum observed supervisor overrun is about 1.83 ms, not a
real-time bound. Native C++, sanitizers, wheels and moving-parent qualification
were not rerun; the fixed qualified native package is unchanged.

Implementation checkpoints are `8c2c43b` and `2651ca5`. Raw graphs, observations
and preferences remain local; the compact receipt carries their source hashes.
