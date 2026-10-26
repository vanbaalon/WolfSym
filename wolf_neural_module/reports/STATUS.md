# Neural simplifier status — 26 October 2026

**A v3 model now guides native search. No neural advantage is established and no
model is production-promoted.** NS-2 v2.1 remains the governing specification.
Frozen tests remain closed; extracted research expressions remain evaluation-only.

**All three seeds now pass the frozen local fitting and retention gate.**
[Receipt](round24_training_stability.json): zero benefit-head initialization
plus uniform full-case epoch permutations achieves new fitting regrets
**0.00250 / 0.00367 / 0.00367**, with old-fitting retention in every seed.
Data, loss, architecture, twenty epochs and 260 updates per model are unchanged.
Both reference arms reproduce prior weights exactly.

Initialization alone still fails at 0.05746 / 0 / 0; the sampling follow-up
removes that remaining large seed-dependent error. Its mean regret is 82.9%
below the paired zero/mechanism reference. Sampling weights change as well as
replacement, so this does not isolate replacement alone. Every case receives
exactly twenty visits under the final recipe, versus 6–76 in the reference.
Residual mistakes and two unresolved live choices per final model remain;
these scores are known-only fitting evidence, not generalization or solver benefit.

[The recipe and all three final checkpoints are frozen](../configs/round24_stable_fitting_recipe.json)
before new validation. Next evaluate unused mathematical roots with declared
mechanism/size coverage and paired baselines. No retired cohort is retuned.
All checkpoints remain diagnostic-only and rejected by the search loader;
the runtime model and original failed curriculum gates remain unchanged.

All **18,432 NumPy/MLX/native prediction rows**, sampler exposure/RNG checks,
frozen heads and exact resume checks pass. Tests: **760 ON / 604 OFF**, with
156 optional skips. Mathematical/feature evidence comes from unchanged R23
data. [Results and limits](../docs/PERFORMANCE_ROUND_19.md).

**Twelve constructor roots are admitted; proper-target traces supply both directions.**
[Receipt](round23_mechanism_training.json): six nested-elimination and six
coordinate-pullback inputs pass current-runtime isolation and ancestry checks.
Own root IDs and frozen assignments remain unchanged. Root-only comparisons
still lack numerator wins; the useful archived action targeted a proper
subexpression. The corrected pass supplies **25 local panels / 89 resolved
returns**, including **eight numerator-factoring wins and eight root-factoring
wins**, each direction spanning four mathematical roots.

Six matched scratch fits use identical 103-panel inputs and mechanism-uniform
sampling. Visible labels reduce known-only fitting regret **0.13714 → 0.03698**
(73.0%, every seed improves). Visible-label seeds score **0.01118 / 0 / 0.09975**.
Retention passes, but two seeds miss the frozen 0.01 tolerance, so the full
fitting gate fails. Unknown live choices remain reported. This establishes
informative fitting data, not generalization or solver advantage.

One seed fits the resolved choice table perfectly, and the exact linear pair
diagnostic fits twenty observed pair differences to 2.14e-9 residual. Next test
benefit-head initialization and optimization stability using fitting data only;
do not choose the winning seed for deployment or spend another evaluation cohort.

All **22,857 edge replays / 1,108 sampled modular checks / 136 feature rows /
9,216 prediction rows** pass. Mechanism-balanced training resumes exactly and
keeps frozen heads unchanged. Tests: **753 ON / 601 OFF**, 152 optional skips.
No held/evaluation expression or feature was reopened. Runtime checkpoint and
original failed gates remain unchanged. [Results](../docs/PERFORMANCE_ROUND_19.md).

**The remaining factoring gap is a constructor-coverage problem to test.**
[Receipt](round22_factoring_probes.json): two held-free probes generate forty
checked construction moves from five states of two existing Cayley–Bézout roots.
Both admitted eight-panel sets have four root-factoring wins, four near ties,
and **zero numerator-factoring wins** on the score grid. First-pass models and
controls already fit at 0.005 regret; the second pass skips training because
opposite-direction coverage is absent. Both data gates fail. There is no basis
yet for enlarging the network from these one-direction probes.

The new metadata-only mechanism audit explains a hidden distribution shift:
both fitting roots are **flat linear elimination**; retired failures are
**nested elimination** and **coordinate pullback**. Only **17/23** prior cohort
records have a component represented in the actual scratch-fitting view and
**11/23** a matching declared mechanism. The broader inner-fit ancestry
allocation does not imply actual supervision for each recipe. Previous scores
and partitions remain unchanged.

Twelve unused owned-constructor candidates are staged—six nested-elimination,
six coordinate-pullback—with protected evaluation/global keys excluded. They
remain unadmitted pending current-runtime rescreening and explicit fitting
ancestry admission. Collect opposite-direction action pairs there before more
training or a new evaluation cohort. No retired evaluation expression was read.

All **6,934 graph edges / 40 construction moves / 6,768 prediction rows** pass
fresh qualification; all **355 selected modular checks** pass. Tests:
**745 ON / 595 OFF**, 150 optional skips. Runtime model and original failed
gates are unchanged. [Protocol and mechanism diagnosis](../docs/PERFORMANCE_ROUND_19.md).

**Broader coverage improves fresh-instance rankings, but fails the overall gate.**
[Receipt](round21_contrast_coverage.json): 24 fitting-only contrast queries add
54 resolved returns across eighteen typed combinations. Six matched scratch
fits use the same 78 fitting panels and exclude all old held tensors. Final
models are frozen before opening 23 fresh inputs across twelve familiar fitting
ancestry groups and three sizes. Twenty-one panels / 83 actions resolve.

Mean fresh best-known NS2 ranking regret improves **0.10937 → 0.03401** in every
paired seed (68.9% average reduction), but constant scores still win at
**0.02978**. Both component-clustered intervals include zero. The predeclared
local ranking gate fails; no solver-speed or independent-template advantage is
claimed. Three canonical-duplicate training panels, masked returns and the
wronskian one-input shortage remain reported.

Annuity and discrete-correlation errors are repaired. Two Cayley–Bézout inputs
cause **80.3%** of remaining regret and require opposite factoring choices; that
fitting family has no resolved numerator-factoring example. Next prioritize
family-specific paired contrasts and opposite ranking directions, with a
held-free fitting probe before a new evaluation cohort. Keep these 23 inputs
evaluation-only; normal training loaders now explicitly reject them.

All **26,960 edge replays / 1,359 sampled modular checks / 7,272 prediction
parity rows** pass. Tests: **737 ON / 591 OFF**, 146 optional skips. All six
checkpoints are diagnostic-only, with unchanged runtime policy and original
failed gates. [Protocol and diagnosis](../docs/PERFORMANCE_ROUND_19.md).

**A focused coverage repair improves the inspected learning diagnostic.**
[Receipt](round20_typed_coverage.json): three fitting-only contrast panels on two
existing states add nine resolved returns, including three `den(expand)`
observations. The matched hidden-label versus visible-label scratch comparison
reduces mean held NS2 ranking regret **0.02361 → 0.00333**, improving all three
seeds; the frozen constant baseline is **0.00500**. Each visible-label model
repairs the held HMM choice. Other informative held choices are unchanged.

This follow-up uses the already-inspected four resolved holdout panels, so its
result is exploratory. It does not establish independent generalization or
solver performance. Both arms use the same inputs, fixed root assignment,
twenty epochs and 160 updates per seed. All six checkpoints remain diagnostic
and cannot guide search. The original negative diagnostic remains intact below.

Fresh audits pass **1,598 edge replays / 68 sampled modular checks**, all
**5,688 NumPy/MLX/native predictions**, paired samplers and frozen heads. Tests:
**733 ON / 588 OFF**, 145 optional skips. Next freeze systematic fitting-only
typed-operation/operand-role contrast acquisition, then evaluate on fresh root
instances before ancestry transfer and equal-wall-time B2/hybrid comparisons.
No runtime model change or production promotion. [Details](../docs/PERFORMANCE_ROUND_19.md).

**Six clean scratch-learning diagnostics are trained and checked.**
[Receipt](round20_clean_fit.json): three seeds × feasible-floor weights zero/one,
140 updates each, with fifteen fitting roots and five held roots. The floor
term improves held teacher-action NS2 regret in every paired seed: mean
**0.02694 → 0.01519**. Constant scores still do better at **0.00500** on the four
resolved holdout panels. This fails the small learning comparison; it is not a
native B2 solver comparison or a model promotion.

The floor term repairs the partition-function Horner choice in all seeds.
One HMM collect-versus-denominator-expansion decision accounts for **89%** of
remaining floor-arm regret. Fitting labels have two `num(expand)` examples and
no resolved `den(expand)` example. Next acquire matched typed-operation contrasts
on fitting states, retaining this negative result and treating further results
on the now-inspected holdout as exploratory.

All **5,472 NumPy/MLX/native predictions**, paired sampler orders, frozen heads
and exact resume checks pass. Final tests: **730 ON / 586 OFF**, 144 optional
skips. A [bounded manifest-reader fix](round20_clean_fit_resume.json) makes repeat
invocations reuse the completed fits without additional updates or hash changes.
All six checkpoints are diagnostic-only and rejected by the search policy
loader. The selected runtime checkpoint, reserved transfer groups and failed
original gates remain unchanged. [Results](../docs/PERFORMANCE_ROUND_19.md).

**Intermediate decisions now have checked supervision and teacher-lineage gates.**
[Receipt](round20_prefix_supervision.json): two independently compiled views have
64 local panels each, reusing the same 20 fit roots across ten ancestry groups.
The deterministic view provides 33 resolved sibling observations (27 multistep);
the mixed view provides 32 (28 multistep) and seven growth-first decisions.
Suffix horizons and recent targets are checked; prefixes are not new families
or historical search resumes. The strict clean-teacher loader accepts the
deterministic data and rejects 41 legacy-derived engineering panels.

All **1,608 feature rows**, NumPy/MLX loss/gradients and **16,668 fresh anchor
edge replays** pass. Tests: **727 ON / 584 OFF**, 143 optional skips. The mixed
view has three finite-teacher point targets weaker than their checked route
bounds; those need reconciliation before mixed value fitting. Deterministic
overlaps have no such conflicts. Next freeze a small scratch-learning diagnostic
on deterministic data with fit-root holdouts. Zero optimizer steps or promotion
run here, and the original failed curriculum gate remains failed.
[Implementation and limits](../docs/PERFORMANCE_ROUND_19.md).

**The failure-directed training-data batch is checked and complete.**
[Receipt](round19_targeted_routes.json): 27 registered fit siblings produce
**38 checked routes / 37 first-action bounds in ten groups**, including 34
multistep and four growth routes. Focused, equal-budget unguided sibling searches
provide **71 resolved action observations, 61 multistep**. The new graphs pass
fresh replay of **17,275 edges**. All 333 feature rows match native C++; mixed
NumPy/MLX loss and gradient checks pass. Tests: **724 ON / 583 OFF**, 141 skips.

All four growth routes come from the unchanged neural teacher; three reach
smaller results than the longer B2 teacher on those fit roots. This diagnoses
complementary routes, not a fair timing comparison. The B2-only plateau gate
still fails at **15 routes / six groups / six multistep / zero growth** across
both planned batches. No training or promotion runs. Next stage mixed-teacher
prefix decisions, retaining the failed original gate. For clean inner transfer,
teacher ancestry must also be fit-only: R7-derived targets and nominations remain
engineering diagnostics even when the student starts from scratch.
[Details and next protocol](../docs/PERFORMANCE_ROUND_19.md).

**Unused fit-instance confirmation and wall-time sensitivity are complete.**
[Receipt](round19_fresh_confirmation.json): 24 new mathematical instances across
all twelve fit ancestry groups, three unchanged selected checkpoints, and **575
replayed search paths**. The first comparison retains 143 complete pairs and
explicitly censors one lost B2 result; its allowance was not rerun. A separate
high-ceiling comparison has all 144 pairs. Its mean neural gains versus B2 are
**+2.09% at 0.1 s / +1.04% at 1 s**, but both component-clustered intervals include
zero. No overall advantage or independent transfer is established.

The higher ceilings move most one-second requests from action limits to wall
time. Pole and sensitivity cases improve most; HMM, elimination and some
partition-function cases expose inferior continuations. Next collect checked
routes and resolved sibling-action anchors for those failure mechanisms, with
positive controls and the existing breadth/transfer gates. The 24 confirmation
inputs remain evaluation-only. Tests pass **720 ON / 581 OFF**, 139 optional
skips. No optimizer step, selected weight, default or native source changes.
[Results and next work](../docs/PERFORMANCE_ROUND_19.md).

**The route targets are refreshed and loadable by the training pipeline.**
[Receipt](round19_route_bound_refresh.json): 157 non-identity observations become
71 unique candidates, **42 admitted routes and 40 first-action-conditioned
bounds across 15 fit panels**. Eight old first-action bounds strengthen.
Terminal and penalized bounds retain separate witnesses; unknown actions and
unmeasured timing heads stay masked. The proof-backed loader rejects corruption
and wrong-action credit. All 161 unique edges pass the required checks.

Tests pass **714 ON / 575 OFF**, 139 optional skips. All 180 feature rows match
native C++; NumPy/MLX loss parity and finite gradients pass. Zero optimizer steps
run, and no new search, selected model, default or frozen role changes. These are
familiar fit states, so original breadth/transfer gates remain open. The fresh-fit
confirmation above follows this refresh; matched training still requires resolved
anchors and the earlier curriculum gates. [Implementation and limits](../docs/PERFORMANCE_ROUND_19.md).

**Fifteen checked growth routes now come from existing fit-only graphs.**
[Source and ordering receipt](round19_barrier_sources.json): 15 routes / five
reused ancestry groups, 36 exact/independently checked edges, fresh v3 catalogue
correspondence and standalone runtime-domain checks. No graph corpus is copied.
The historical authored source stays outside this fit: its 436-record connected
TRAIN component overlaps the reserved Cramer-solve lineage; 64 records already
belong to validation. Original source flags and frozen roles stay unchanged.

In one randomized block on these 15 familiar fitting states, the **unchanged
selected neural model versus B2 is 4/9/2 at 0.1 s and 5/7/3 at one second**,
with mean normalized gains +2.04%/+1.40%. Twelve states were explicit old
training queries. This is conditional diagnostic evidence, not transfer or new
training benefit. Forcing stored routes loses on average at one second against
its matched control; targets need refreshing per first action. All **150 control
paths replay**. Tests pass **711 ON / 573 OFF**, 138 optional skips; native code
is unchanged. No fit or promotion ran, and the original curriculum gate remains
failed. [Results and next work](../docs/PERFORMANCE_ROUND_19.md).

**The inner split is frozen and the first longer-route batch is complete.**
[Receipt](round19_bridge_curriculum.json): **12 fit / 4 transfer groups**,
48/16 prepared roots. Only **13 of 47** old witness bounds may fit; 34 stay
reserved. A fit-only batch of 12 larger inputs yields four checked routes in two
groups, including two three-action continuations and no growth routes. It fails
the frozen breadth/growth gate, so no model fit runs. Twelve returned paths replay
and four source panels validate; all 16 transfer roots stay outside collection.

Eight inputs improve without a qualifying delayed breakthrough; one has no
observed improvement and one lacks a final trace. Audit a harder authored
construction source before spending the second batch. Do not relax the gate or
reshuffle roles. Final Python checks pass **703 ON / 567 OFF**, 136 optional skips;
native code and its prior qualification are unchanged.
[Detailed results and next action](../docs/PERFORMANCE_ROUND_19.md).

**Round nineteen candidate correspondence passes.** Native **0.3.10** captures
bounded enumeration context and exposes recent-target enumeration. All nine
existing TRAIN bridge panels match **1,524 observed action IDs** in order;
27 creation steps replay and nine serialized panels validate 1,091 pending
actions. The three old coverage exclusions were caused by enumerating with the
legacy profile while searching with audit-lazy. Three additional teacher guard
identities are mapped explicitly. Matched teachers now honor captured panels.
[Receipt](round19_frontier_context.json), [implementation and correction](../docs/PERFORMANCE_ROUND_19.md).

Qualification: **695 ON / 561 OFF**, 134 optional skips, **101 / 74 C++ tests**,
ASan/UBSan and TSan at 5,696 assertions each, and nine unchanged default traces.
This earlier candidate-only receipt runs no new search or training. The split
and first collection results are now recorded above.
Deterministic v3 recipes, matched three-seed scratch transfer experiments and
parallel portfolios remain queued in the original planning manifest.

[Round eighteen](round18_plateau_bridges.json) implements a checked **B2 plateau
bridge miner**, opt-in denominator memoization and an optional **one-sided
witness loss**. Thirty-two owned TRAIN roots yield nine checked bridges / six
components, mostly one-step and with no growth routes. Six remain in a fresh-root
catalogue; a conditional offline oracle beats B2 on 4/6 short decisions, exposing
specific poor neural ranks and three target-coverage exclusions. Matched teachers
produce 39 resolved action targets. Censored checked witnesses add one bound;
a cheap old-TRAIN scan recovers **47 more bounds** without new algebra.

Two experimental 64-update fits compare witness loss on/off. A post-hoc repeat
on six fitting states gives **2 / 4 / 0 at one second against the selected parent**,
but includes a short-budget regression and supplies no transfer evidence. No
checkpoint is promoted. Memoization avoids about 47% of repeated denominator
requests but fails the final-quality gate, so remains off by default. All **416
returned paths replay**. Final tests: **691 ON / 559 OFF**, 132 optional skips,
99/74 C++ tests, ASan/UBSan and TSan at 5,568 assertions each; default traces stay
unchanged. [Results, limits and next targeted experiment](../docs/PERFORMANCE_ROUND_18.md)
prioritize actual-frontier data, longer/growth bridges, and TRAIN-component
transfer with matched witness-loss updates before outer validation.

Native **0.3.8** adds bounded deferral and one larger retry within the original
allowance. [Round seventeen](round17_deferred_retries.json) replays **363 returned
paths**, including three offline saved-route reachability checks. At one second,
retry B2 versus capped B2 is **3 / 13 / 0**, and retry neural versus capped neural
is **3 / 13 / 0**; retry neural nearly restores uncapped endpoint quality. A
2,957-leaf case reaches **743 with retry B2**, versus 2,957 without caps/retry.
The hybrid still fails its preservation and neural-comparison gate, and short
retries report no incumbent improvements. All controls remain opt-in. The
[optimization contract, results and next tasks](../docs/PERFORMANCE_ROUND_17.md)
prioritize proposal-work reuse, then incumbent/budget-aware computation selection
before another model fit. Qualification passes **682 ON / 552 OFF**, 130 optional
skips, **98 / 74 C++ tests**, and native sanitizers with 5,553 assertions each.
Default fixed-work traces and selected weights remain unchanged.

Native **0.3.7** adds opt-in per-attempt limits and immediate neural takeover on
an attempt timeout. The [round-sixteen comparison](round16_attempt_limits.json)
rejects the blanket 50 ms / quarter-remaining cap: capped hybrid versus ordinary
hybrid is **0 / 14 / 2** at 0.1 s and **1 / 13 / 2** at one second. It rescues
the stalled 2,957-leaf case to 2,073, but loses valuable larger-input continuations.
The [post-hoc action diagnosis](round16_attempt_failure_diagnosis.json) matches
six censored actions to successful uncapped selected paths: useful factoring
takes 93–95 ms and numerator work 139–140 ms. Bounded deferral/retry is now tested
above; proposal-work reuse and fresh budget-aware supervision remain open.
[Contract, results and staged next changes](../docs/PERFORMANCE_ROUND_16.md).
All **264 returned paths replay**. Qualification passes **679 ON / 551 OFF**,
128 optional skips, **97 / 74 C++ tests**, and native ASan/UBSan and TSan with
5,493 assertions each. Default traces and selected weights stay unchanged;
attempt limits and handoff remain opt-in, with no wider or frozen evaluation.

The user's **deterministic-first, neural-on-plateau** mode is implemented in
native 0.3.6 and the public API (`handoff=True`). The [round-fifteen screen](round15_handoff.json)
replays 288 returned paths. Handoff versus B2 is **6 / 23 / 3** at 0.1 s and
**1 / 31 / 0** at one second; one-second quality is worse than neural-from-start.
The gate fails, so handoff stays opt-in. It escapes some plateaus, but a long
deterministic operation can prevent takeover. Bounded attempts are now tested
above; proposal-work reuse and budget-specific supervision remain open.
[Contract, use and results](../docs/PERFORMANCE_ROUND_15.md). Qualification passes
**676 ON / 550 OFF**, 126 optional skips, native sanitizers and unchanged default
B2 traces. No selected weights, public default or frozen-test access changes.

The [round-fourteen typed-proposal screen](round14_typed_proposals.json) passes
catalogue parity and saved-path replay, then runs 192 targeted TRAIN requests
and 48 separate trace diagnostics. A 96-request repeatability check confirms
two local gains: a 341-leaf policy case reaches **119 versus 163–167** at 0.1 s;
typed B2 reaches **713 versus 2,957** at one second on a large case. A short B2
regression (**166 versus 79**) also repeats. The predeclared preservation gate
fails, so no wider screen, new model or default promotion follows. The
[results and next patch](../docs/PERFORMANCE_ROUND_14.md) prioritize reusing work
across proposal batches and bounding individual attempts, then budget-specific
relative supervision. Tests pass **672 ON / 549 OFF**, with 123 optional skips;
ON/OFF C++, ASan/UBSan and TSan pass, and default B2 traces stay identical.
Endpoint timeouts retain identity fallbacks; no equality disagreement is reported.

The [round-thirteen proposal screen](round13_proposals.json) implements an opt-in
staged catalogue in native 0.3.4 and replays 544 returned paths. Four known startup
failures now reach a first action in about **1–3 ms**. Final quality does not pass
the promotion gate: staged policy versus legacy is **3 / 58 / 3** at 0.1 s and
**1 / 60 / 3** at one second; B2 regresses at the short budget. Saved TRAIN wins
also weaken in a few cases. Keep the **legacy proposal schedule and selected
round-seven model**. Next: cheap provably eligible typed proposals without a
forced primitive move, then bounded individual operation attempts and fresh
relative supervision. See [results and revised intervention](../docs/PERFORMANCE_ROUND_13.md).
Qualification passes **669 ON / 549 OFF**, with 120 optional skips; ON/OFF C++,
native ASan/UBSan and TSan pass, and nine default B2 traces are unchanged. One
endpoint check exhausted its time and returned identity; no equality
disagreement is reported. No model, public default, frozen test or notebook
training boundary changes.

The [round-twelve TRAIN screen](round12_train_headroom.json) completes 640 checked
requests on 64 distinct inputs / 16 ancestry components. Most old graph endpoints
are weaker than the current solver; oracle ordering has no clear global gain.
Three complete short-budget traces exhaust enumeration before any action is
attempted. A separate existing-feature capacity probe improves **17/25 to 25/25
correct TRAIN preferences**, passing the small memorization gate without exporting
a checkpoint. Next: incremental proposals and fresh baseline-relative preferences,
then inner-TRAIN component transfer. See the [implementation decision](../docs/PERFORMANCE_ROUND_12.md).
At that checkpoint, tests passed **666 ON / 548 OFF**, with 118 optional OFF skips. No runtime model
or public default changes.

The [case analysis](neural_case_analysis_2026-10-25.json) separates the selected
policy's repeatable large-expression wins from target-choice errors, stalled
rational continuations and budget-dependent regressions. It validates 5,400
historical request artifacts without new searches or fits. The selected policy
beats B2 on 69 / 57 / 18 short-budget requests for 24 inputs above 1,000 leaves;
the rejected scheduler regresses on that slice, 6 / 20 / 46 versus matched legacy.
Replayed examples distinguish whole-input versus subtree factoring and recover a
missed partial-fraction route. Just 0.54% of scheduler TRAIN labels contribute
about 85% of its squared error. The [revised next-round gates](../docs/NEURAL_CASE_ANALYSIS_2026-10-25.md)
prioritize target-aware, budget-aware decision quality and preserved TRAIN wins
before another global score change or native timing campaign.

The [round-eleven score experiment](round11_scheduler.json) completed 1,800
replayed paths. Its new score regresses; no promotion. Safe optional inference,
three fitted sidecars and native qualification are complete. The selected
round-seven floor-cost policy remains the research reference.

The [round-ten cost control](round10_costs.json) keeps policy weights and data
fixed while comparing floor, global and per-operation cost estimates. Operation
medians reduce held log2-time error by 11.3% versus the global baseline, but
**show no clear timed search gain**: versus floor, 5 / 287 / 8 at 0.1 seconds and
4 / 287 / 9 at 1 second; both paired intervals include zero. All 2,400 paths
replay. Retain the round-seven floor-cost reference. The subsequent versioned,
same-witness terminal/step decomposition also failed its timed promotion gate.

The [round-nine acquisition pilot](round9_acquisition.json) adds checked detour
queues and opt-in consumed-CPU scheduling. Twenty jobs used 120.96 teacher
CPU-seconds and admitted 17 panels / 16 informative, including eight growth
panels. Actual failure/uniform/detour shares were 42.49% / 31.55% / 25.95%; the
small soft-threshold pilot misses the exact 50/25/25 mix. All 16 touched graph
families regenerate and 3,607 edges replay. No new model was fitted or promoted;
the round-seven reference remains selected.

The [round-eight source/data experiment](round8_performance.json) is complete.
It adds 353 unique checked TRAIN panels (290 informative) from four existing
ancestry groups, 512 student-capture requests and six matched fits. The broader
mixture does **not** replace the round-seven reference: versus that reference it
scores 22 / 247 / 31 at 0.1 seconds and 23 / 243 / 34 at 1 second, with a negative
one-second paired development interval. All 1,800 timed paths replay. These are
reused development groups; no neural-benefit or production claim is made.

The [round-seven results](round7_performance.json) add objective-correct metrics,
bounded TRAIN decision tracing, an opt-in checked-evidence handoff and a matched
failure-data pilot. The [round-six results](round6_performance.json) add opt-in protected exploration
and nine matched objective fits. The [round-five controls](round5_performance.json) add qualified loss replay,
a TRAIN-only operation prior and frozen cost-head experiments. The
[round-four record](latest/round4.json) contains the broader owned-data and
training experiment. [Round three](latest/round3.json) preserves the first v3
controller qualification. [Round two](latest/round2.json) preserves the
Horner, baseline and Mathematica diagnostics.

| Workstream | Current evidence | Decision |
|---|---|---|
| V3 learning | Explicit 413-feature / eleven-operation contract; conditional NumPy, MLX and native inference; three seeds trained | Compatible research checkpoints work; v2 remains supported |
| Owned input coverage | 5,520 proposals screened; 1,576 TRAIN / 500 development-validation inputs selected; 52 TRAIN recipes in 16 ancestry components and 31 validation recipes in seven components | Historical partitions retained; protected keys checked; 424 TRAIN inputs, eight TRAIN recipes and 23 held groups short of proposed targets |
| Automatic supervision | 400/100 seed tranche; 8,368 states / 60,352 replay-audited edges; 747 additional TRAIN intermediate panels | 1,147 TRAIN panels / 100 unchanged held roots; one shared expression garden; unknown moves masked; graph values are best known, not optima |
| Expert iteration | Prior round: 63 TRAIN-only student jobs and 30 additional panels | New round first measures broader owned supervision; the planned teacher CPU allocation and further failure mining remain open |
| Scheduling | Lazy pending actions use predicted continuation benefit and operation time; reported guidance is about 5.8% of observed learned wall time | Partial telemetry on interrupted workers; no default B2 promotion |
| Round-four comparison | 100 held development inputs × three seeds × two budgets: **146 wins / 355 ties / 99 losses** against B2 | Qualified resident-v2; seven ancestry components; interval includes zero; no neural-benefit claim |
| Previous-model control | Same inputs/budgets: new models **218 wins / 250 ties / 132 losses** against prior models | Descriptive development improvement; training work differs and frozen generalization remains unmeasured |
| Inverse control | Natural TRAIN roots: zero verified reverse paths; 50 easy factor/expand controls share one mechanism; garden versus inverse: **29 wins / 218 ties / 53 losses** | Same inputs, architecture and 16 updates per seed; no garden-data advantage; natural-computation ablation remains open |
| Untrained control | Initial random model: **43 wins / 147 ties / 110 losses** against B2 at 0.1 s; broader trained model versus initial model: **131 / 114 / 55** | Some descriptive learning signal; neither result satisfies the baseline-benefit/frozen-test promotion gate |
| External notebook capture | 100 converted files snapshotted; zero statically admitted inputs; converter capture API and taint/guard checks implemented | Unsupported definitions and translation losses remain ineligible; need bounded resolved intermediates; research inputs remain evaluation-only |
| Trust | Progressive independent incumbents; source sample cache; v3 exact domain implication; intermediate-guard retention; randomized content-sign parity | Exact, independent and modular statuses stay separate; no production certificate |
| Parent convergence | Checked deterministic B2 adapter with typed actions, all-equal targets, explicit empty/zero semantics and resource/form metadata | Fixed-parent regression gate passes; learned lazy-frontier consolidation and moving-HEAD qualification remain open |
| Round-four verification | 576 module tests ON; 477 / 99 optional skips OFF; expanded shared garden: 8,768 states / 64,131 edges replay-audited | 1,297 goal queries / 15,564 labels indexed. Native code unchanged in that round; moving-parent and wheel checks remain open |
| Round-five loss inventory | All 198 selected paths from 99 qualified losses replay; every loss has completed worker telemetry | More identity results and fewer distinct children under guidance on these losses; termination limits are symptoms; complete causal attribution remains open |
| Cheap operation control | Prior fitted on 1,147 TRAIN panels / 16 ancestry groups, without reading validation tensors: 77 / 177 / 346 against B2; original learned model 348 / 177 / 75 against prior | Expression-dependent ranking beats this rigid prior; the three deterministic repeat slots are not independent fitted models |
| Frozen cost control | Floor-cost versus original learned model: **38 / 238 / 24 at 0.1 s; 22 / 271 / 7 at 1 s**, with small positive paired development intervals | Candidate for matched objective controls; sequential runs on seven reused groups; 1-second interval against fresh B2 includes zero; no production promotion |
| Round-five module checks | **585 ON; 486 / 99 optional skips OFF**, full float32; original and cost-control paths replay and native scores agree with NumPy | Original learned checkpoints/defaults remain unchanged; moving-parent and new wheel checks remain open |
| Matched objective training | Three losses × seeds 0/1/2, exactly 288 updates each, identical sampler schedules; final matched checkpoints share floor-cost inference | Policy-only has no clear timed gain; terminal-only regresses short-budget search despite better offline regret; retain the work-penalized full objective |
| Protected shared exploration | Runtime 0.3.1 offers explicit period-four B2 ordering over the retained queue. Versus unprotected: 20 / 255 / 25 at 0.1 s, positive normalized-cost interval; 21 / 272 / 7 at 1 s, interval includes zero | Larger short-budget improvements outweigh more frequent small regressions under the declared cost metric; default remains disabled; no generalization or production promotion |
| Round-six qualification | **589 ON; 487 / 102 optional skips OFF**; 86 CTest ON / 74 OFF; ASan/UBSan and TSan each 218 assertions / 12 cases; nine identical old/new default B2 smoke traces; 4,800 comparison paths replay | Frozen parent plus adapter; bounded queue and worker integration checked; moving-parent and wheel gates remain open |
| Round-seven measurement | Objective-specific selection metrics; bounded native events; 512 TRAIN requests across 32 roots / 12 existing components; repeated callback checks used 4.06 / 96.78 observed seconds | Internally issued, source/domain/resource/deadline-bound evidence reuse is opt-in; default checking retained; truncated events prevent complete causal attribution |
| Failure-data pilot | 48 teacher requests, 38 checked panels / 36 informative, 69.13 teacher CPU-seconds; 34 replacements from 24 roots in matched 1,147-panel arms | Six MLX fits, three seeds, 288 updates each; same sampler RNG and byte-identical round-six control parameters; no new independent ancestry or scale-gate completion |
| Matched data comparison | Failure-enriched versus control: **102 / 431 / 67 at 0.1 s**, positive descriptive interval; **70 / 479 / 51 at 1 s**, interval includes zero | Worse offline regret in every seed; retain end-to-end selection; broaden TRAIN mechanisms before promotion. Three seeds and two timing blocks reuse seven development groups |
| Round-seven qualification | **618 ON; 510 / 108 optional skips OFF**; 87 CTest ON / 74 OFF; ASan/UBSan and TSan each 450 assertions / 13 cases; 3,600 comparison paths replay | Nine unchanged default B2 smoke traces; no defaults/model promotion; current-parent and fresh-wheel checks remain open |
| Shared-garden re-audit | **566 families / 8,995 states / 66,866 edges**, all replayed with regenerated owned origins and independent endpoint checks | Zero quarantines, unchecked edges or template overlap; historical and new counts combined; no production certificate |
| Round-eight source yield | 192 proposals screened; 120 TRAIN inputs selected in four existing groups; 96 taught roots / 88 informative panels in 848.12 teacher CPU-seconds | Strong yield differences by computation; only four selected inputs exceed 1,000 leaves; new best paths reach three actions with no temporary growth |
| Round-eight automatic labels | 257 unique checked-graph intermediate panels / 202 informative; available view has 1,500 TRAIN panels; new 96 families / 15,313 edges replay | Existing tensors remain references; repeated-view duplication fixed; 353 total new panels / 290 informative, not independent families |
| Round-eight matched fitting | 128 replacements from 90 roots; six 288-update MLX fits; identical ancestry-sampler RNG; byte-identical round-seven control weights; NumPy/MLX/native checks pass | Two seeds improve offline regret, one worsens; broader mixture regresses timed one-second search; retain round-seven research reference |
| Round-eight checks | **632 ON; 520 / 112 optional skips OFF**; 512 captured and 1,800 timed paths replay | No C++ changes or new native/sanitizer/wheel runs; uses previously qualified fixed-parent package; moving-parent gates remain open |
| Round-nine detour supply | 64 captured roots yield 142 failure / 64 uniform / 326 other-detour jobs; 318 visited growth states replay | Sixteen roots have measured student losses; timing-based acquisition membership, correlated states and no new independent ancestry |
| CPU-feedback acquisition | 20 jobs / 120.96 completed teacher CPU-seconds; 17 admitted / 16 informative; eight growth panels; six checked endpoints smaller than original student inputs | Actual CPU shares 42.49/31.55/25.95, not exact target attainment; soft overshoot 0.96 seconds; no interrupted CPU in this pilot |
| Round-nine checks | **638 ON; 524 / 114 optional skips OFF**; 16 touched families / 3,607 edges replay | Historical edges included; not a full garden audit; fixed-parent package reused with no C++ changes or new native/sanitizer/wheel runs |
| Round-ten cost calibration | 5,043 TRAIN timers / six right-censored bounds; 1,180 held timers; global log2 MAE 1.7645 versus per-operation 1.5653 | Selected-action time only; no held censored samples or cold shared-kernel guarantee; floor intentionally suppresses the cost term |
| Frozen-policy cost comparison | Nine exports across three policy seeds; policy/stop unchanged; NumPy/native parity; 2,400 interleaved checked paths at 0.1 / 1 seconds | No clear per-operation advantage over floor or global; retain floor; no new policy optimizer updates or native changes |
| Round-ten checks | **644 ON; 530 / 114 optional skips OFF**; no reported verification/controller-failure events | Three historical no-worker identity placeholders are not controller failures; future envelope telemetry distinguishes unavailable worker observations from absent model requests |
| Round-eleven scheduler heads | Joint endpoint/work witnesses at horizons 1..8; 63,688 TRAIN / 9,440 development observed action-horizon targets; three frozen-policy sidecars | Slightly better joint MSE than constant controls, but neither head's MAE beats the horizon control; ratio tails and local-versus-root objective scope disclosed |
| Round-eleven timed score | 1,800 replayed paths; decomposed versus compute-matched legacy: **33 / 137 / 130 at 0.1 s**, negative paired development interval; **38 / 166 / 96 at 1 s**, interval includes zero | Reject promotion; retain round-seven floor-cost reference. The sidecar's inference alone also reduces short-budget quality; optional score stays disabled |
| Round-eleven qualification | **654 ON; 537 / 117 optional skips OFF**; 89 CTest ON / 74 OFF; ASan/UBSan and TSan each 475 assertions / 15 cases; nine unchanged default B2 traces | Native 0.3.3, safe parent-bound checkpoints and NumPy/MLX/native parity; frozen parent plus adapter, no moving-parent or fresh-wheel qualification |
| Post-hoc case diagnosis | 100 roots / 5,400 validated historical artifacts; recipe, size, budget and repeat-consistency slices; eight detailed selected-path replays; four diagnostic unit tests | Useful factor/collect/Horner routes coexist with wrong-subtree choices and missed rational continuations. TRAIN tail domination is measured; no new model fit or causal/generalization claim |
| Round-twelve headroom screen | 64 TRAIN roots / 16 components; 50 improving graph paths fully qualify; 640 returned paths replay | Only five old teachers beat the policy at 0.1 s, one at 1 s; no global oracle advantage. Retain current policy and collect relative improvements rather than stale targets |
| Preference capacity gate | 16 TRAIN panels / 14 components / 25 observed preferences; existing conditional features fit 100% versus frozen policy 68% | Passed narrow memorization only; no checkpoint export, live improvement or inner-component transfer claim |
| Proposal startup | Three complete 0.1-second traces exhaust enumeration with zero attempted actions; another reaches its first operation after 56 ms of enumeration | Incremental proposals are now the immediate runtime priority; ranking cannot repair pre-decision latency |
| Round-twelve checks | **666 ON / 548 OFF**, 118 optional OFF skips; no reported verification/controller failures | Fixed qualified native runtime reused; no C++ edits or fresh sanitizer/wheel/moving-parent claim |

The round-four isolated comparison counts IPC and independent admission time inside
shared 0.1 / 1 second allowances, with resident checkpoint loading measured
separately. All selected paths replay. It is not a hard real-time guarantee or
headline test result. The old runner could charge a retired worker's restart to
the next nominally resident request. Qualified reruns explicitly warm before
every request and record that time separately; public cold-start accounting is
unchanged. Interrupted workers retain checked incumbents and partial telemetry.
There are 99 censored time-to-baseline observations among 600 learned runs;
seven workers did not finish within their allowances. Maximum observed supervisor
overrun in round four was approximately 2.3 ms. Across the round-six comparisons,
the maximum observed supervisor overrun was approximately **7.44 ms**; the
round-four value is not a bound on later runs. The [protocol audit](round4_resident_protocol_audit.json)
preserves the superseded resident-v1 measurements; they cannot support learning claims.
Frozen benchmarks and Mathematica answers did not
enter training.

TRAIN root LeafCount now has median 228.5 (validation: 471), rather than the earlier
49-leaf garden median. Best observed bounded paths use multiple steps on 185/400
TRAIN seeds, reach depth five, and temporarily grow on eight seeds. This improves
the seed curriculum but leaves temporary-growth coverage thin. These paths are
offline observations, not optimum certificates.

Next: follow the [round-fifteen revised intervention](../docs/PERFORMANCE_ROUND_15.md)
and [case-driven screening gates](../docs/NEURAL_CASE_ANALYSIS_2026-10-25.md).
The [round-twelve screen](../docs/PERFORMANCE_ROUND_12.md) diagnoses TRAIN mistakes,
conditional headroom and a passed small capacity fixture. Fix incremental proposal
startup without forcing primitive moves and build fresh checked relative preferences before component-disjoint
inner-TRAIN transfer. Preserve saved TRAIN successes and measure both budgets.
The [round-eleven scheduler follow-up](../docs/PERFORMANCE_ROUND_11.md)
implemented same-witness heads but failed its timed gate; the audit's P3 remains
open. The frozen-policy selected-action
cost baseline also ran without a clear timed gain. Measured TRAIN detour queues and consumed-CPU scheduling have a
bounded pilot; exact CPU-share attainment remains unestablished. The broader-source tranche has run and its
negative one-second result is retained. Keep the work-penalized full objective and frozen references;
protected exploration and checked-evidence reuse remain opt-in. Rounds five and
six use the original 1,147 TRAIN / 100 validation panels; round seven replaces
34 TRAIN panels in its matched data arm and leaves validation unchanged.
Qualified loss replay, cost controls, matched objective training and protected
ordering have run; full causal attribution remains open. The earlier
12-observation analysis is historical and superseded. Representation changes
remain conditional on TRAIN diagnostics.
Resolved converter captures, natural reverse
paths, learned parent orchestration and moving-parent/wheel checks remain open.
All NS-2 soundness, scale, benefit and pivot gates remain required.
Antiderivatives remain deferred.
