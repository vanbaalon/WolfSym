# Neural simplifier: current-code audit and literature-backed improvement plan

Date: 24 October 2026. Scope: `wolf_neural_module`, its optional native runtime, training/data pipeline, evaluation reports, and parent integration boundary.

**Recommendation:** retain the checked native search architecture and the small conditional controller. The next investment should be in representative TRAIN failure trajectories, consistent learning/search objectives, calibrated operation costs, and genuinely independent evaluation. A larger network, a new RL algorithm, or wholesale conversion to e-graphs is premature.

This is an audit and proposed implementation plan, not a new governing specification or a promotion decision. [NS-2 v2.1](NEURAL_SIMPLIFIER_PLAN_V2.md) retains its existing gates. The existing [same-day audit](NEURAL_AUDIT_2026-10-24.md) is preserved; several of its conclusions describe an earlier implementation and should not be used as the current baseline.

## 1. Evidence, reproducibility, and limits

The audit distinguishes four kinds of statement:

- **Code finding:** directly supported by the inspected implementation.
- **Reported result:** supported by a saved experiment, not independently rerun here.
- **Fresh check:** executed during this audit.
- **Proposal/inference:** a recommendation or hypothesis requiring a controlled experiment.

Repository HEAD was `d7a998f01354240a4c5f474bf3ec7fd1abcd2314`. The workspace contains unrelated parent edits. Current module source was inspected, while fresh tests used the already staged round-six native package. This does **not** qualify the moving parent or establish that a newly built wheel behaves identically.

Fresh check, from the repository root:

```sh
PYTHONPATH=.build/packages/round6/on:wolf_neural_module/src:.build/legacy/build-neural-priorities-dependencies \
MLX_ENABLE_TF32=0 \
wolf_neural_module/local/venv/bin/python -m pytest -q wolf_neural_module/tests
```

Result: **589 passed in 11.85 seconds**. No training campaign, Mathematica benchmark, C++ rebuild, sanitizer run, or frozen-test evaluation was performed during this audit. No implementation was changed. Benchmark counts below are historical evidence, not fresh performance measurements.

Main evidence sources:

| Source | What it establishes |
|---|---|
| [Round-six results](../reports/round6_performance.json) | Latest matched objectives, protected exploration, native qualification and limitations |
| [Round-five results](../reports/round5_performance.json) | Loss replay, operation prior, and frozen-cost controls |
| [Qualified round-four record](../reports/latest/round4.json) | Owned data, graph supervision, seven held ancestry groups, inverse-control limitations |
| [Round-two record](../reports/latest/round2.json) | Historical oracle scheduling and 200-case Mathematica diagnostic |
| [Feature probe](../reports/round4_feature_probe.json) | No conflicting exact within-panel feature collisions in the inspected TRAIN probe |
| [Native scheduler](../cpp/neural/runtime.cpp) | Actual proposal, queue, guidance, execution and checking behavior |
| [Controller](../src/wolfsymb_neural/learning/controller.py), [training](../src/wolfsymb_neural/learning/controller_training.py), [data](../src/wolfsymb_neural/learning/controller_data.py) | What is predicted, optimized, measured and supervised |

Snapshot hashes for later comparison:

```text
reports/round6_performance.json
  ddcbc583ace9dcbd012f946e50c45ac69d8199a803f2dadf985195a540fd392c
reports/latest/round4.json
  4af46066902c91ed9838f9fde70f12e7ba263bb0a503f2081fee97d9c1ac4254
cpp/neural/runtime.cpp
  d4a6ce9a265dca6c6f3a05d7c6c6f1ba1416678febdd817f04ba64783e5930cd
src/wolfsymb_neural/learning/controller.py
  95eaa377bdb285cbdb133204a1c69be0334b4c35d63a3a0b3b1ffc4dac772858
```

Source line numbers below refer to this snapshot. The literature review is targeted, not an exhaustive systematic review; primary papers and author/publication pages were checked on the audit date. Their results are evidence for possible methods, not evidence that WolfSymb will obtain the same gains.

## 2. What the current module actually does

The supported domain is scalar rational functions over rational coefficients, with bounded integer powers. The model selects exact macro-transformations; it does not supply unchecked algebraic answers. Typed actions bind source, target, operation, arguments and recorded domain. Replacement acts on all equal target occurrences.

The useful current path is catalogue v3, the 413-feature conditional arithmetic controller, and native `audit-lazy` scheduling. The older 462,517-parameter graph model remains a separate experimental path. Calling all of this one neural architecture obscures what was actually evaluated.

Preserve these strengths:

- Exact transformation checking, independent rational endpoint evaluation, guarded replay, and explicit distinction between heuristic search and mathematical certification.
- Cached successful transforms and known no-ops; resource-limited failures are not mathematical impossibilities.
- Lazy pending actions, bounded queues, deterministic fallbacks, and opt-in protected baseline ordering.
- Progressive independently checked incumbents and a process-isolated deadline runner.
- Safe checkpoint formats, versioned feature/action contracts, and NumPy/MLX/native parity checks.
- Whole-ancestry partitions and explicit evaluation-only external expressions.
- Three-seed matched objective controls and candid non-promotion decisions.

### 2.1 Corrections to the earlier audit

| Earlier concern | Current status | Remaining work |
|---|---|---|
| Guidance merely reorders siblings, then executes them all | Superseded for v3 lazy search: actions compete in a shared pending queue (`runtime.cpp:453–476`) | Improve and attribute queue priorities |
| No no-op skipping or size/recent candidate ordering | Implemented in audit profiles; see `runtime.cpp:413`, `actions/__init__.py:107–111` | Measure first-time no-ops and proposal overhead; distinguish legacy from audit baselines |
| Only 12 validation frames and 282 TRAIN frames | Latest view has 1,147 TRAIN panels and 100 validation roots | Only 16 TRAIN and seven held ancestry groups; broader independent coverage still missing |
| Small model cannot fit a small TRAIN set | Conditional controls reached 0.953125–1.0 accuracy on the historical 64-panel fit diagnostic | Recheck fit on the broader, informative subset before scaling capacity |
| No Mathematica comparison beyond 20 cases | Round two includes 200 reused validation inputs at 0.1 s | Matched total-time, broader-budget, independent-family comparison remains open |
| Numbers represented only by sign and bit length | Current encoder retains base-16 digits up to 128 bits and modular residues | Aggregation still loses arrangement information; larger coefficients cause explicit fallback |
| Domain implications and intermediate guards absent | v3 checks new denominator conditions; native result assembly retains intermediate guards | Unify semantics across entry points/catalogues; source-construction domain loss remains |
| Reverse supervision absent | Verified inverse-control infrastructure exists | Natural-seed eligibility was zero; easy control covers one mechanism |

These are reasons to extend the present implementation, not repeat the earlier roadmap.

### 2.2 Current performance evidence

Each round-six comparison below has 100 development roots × three seed slots, covering **seven reused ancestry groups**. Counts are wins/ties/losses for the first method. They are not 300 independent mathematical problems.

| Comparison | Budget | W / T / L | Interpretation |
|---|---:|---:|---|
| Reference controller, reserve 0, versus fresh B2 | 0.1 s | 83 / 170 / 47 | Reported normalized-cost interval includes zero |
| Reference controller, reserve 4, versus fresh B2 | 0.1 s | 91 / 171 / 38 | Positive descriptive interval; still selected/reused development evidence |
| Reserve 4 versus reserve 0 | 0.1 s | 20 / 255 / 25 | Larger improvements outweigh more numerous small losses under the reported metric |
| Reserve 4 versus reserve 0 | 1 s | 21 / 272 / 7 | Reported interval includes zero |
| Policy-only versus matched full work-penalized objective | 0.1 s | 53 / 201 / 46 | No clear advantage |
| Terminal-only versus matched full work-penalized objective | 0.1 s | 41 / 173 / 86 | Worse timed search despite lower offline ranking regret |

Source: [round-six result record](../reports/round6_performance.json). There is useful learning signal, but no established frozen-test neural advantage. The 0.1-second protected arm recorded a maximum supervisor overrun of approximately **7.44 ms**; the smaller round-four maximum in STATUS is not a universal bound.

The recorded Mathematica diagnostic completed 50/200 `FullSimplify` requests and 142/200 `Simplify` requests. B2 lost on quality on 47 of the 50 completed `FullSimplify` cases. Timeouts and unmatched checking costs prevent a headline speed comparison. This does not support a conclusion that scalar simplification is saturated. See [round two](../reports/latest/round2.json), `mathematica`.

## 3. Prioritized findings

### F1 — High: ancestry and trajectory diversity are the main evidence bottleneck

**Reported result.** The owned pool contains 1,576 TRAIN and 500 validation inputs, but the teacher tranche used 400/100 roots. The 1,147 TRAIN panels include 747 intermediate decisions derived from those roots. At teacher freeze there were 8,368 states and 60,352 edges across both splits; these are not all independent TRAIN examples.

Only 8/400 selected TRAIN paths temporarily grow; none of the 100 selected validation paths does. Selected paths reach depth five. Thus the current data does not strongly test the intended advantage of navigating long, temporarily unfavorable transformations. The inverse comparison has zero eligible natural TRAIN seeds and 50 easy seeds from one factor/expand mechanism. [Round-four evidence](../reports/latest/round4.json).

**Recommendation.** Expand independent mechanisms and collect student-visited failure states before increasing parameter count. Count roots, ancestry components, informative panels, path depths, temporary-growth paths and unique transition mechanisms separately. More coefficient variants of one recipe cannot substitute for these dimensions.

### F2 — High: training targets, model-selection metrics and queue priorities have different meanings

**Code finding.** `controller_data.py:244–265` constructs a work-penalized target

```text
q(s,a) = min over observed continuations [ C(endpoint)/C(s) + 0.01 * steps ]
ns2_benefit = 1 - q(s,a)
```

`controller.py:57` trains against that target for `objective='ns2'`. However, `controller_training.py:11–42` calculates CE, regret and accuracy primarily against unpenalized `benefit`; even `benefit_mse` does not switch to `ns2_benefit` for that objective. These metrics are useful terminal-quality diagnostics, but their names and use for checkpoint selection can imply an alignment that does not exist. Round six avoids early-selection confounding by exporting matched final updates; generic training still defaults to selecting by `policy_ce`.

There is a second mismatch. Ignoring clipping, the native pending score is approximately

```text
C(s)/C(root) * (1 - predicted_benefit)
  + 0.01 * (depth + 1) + time_penalty
```

For a perfectly predicted work-penalized label, this becomes

```text
C(endpoint)/C(root)
  + 0.01 * remaining_steps * C(s)/C(root)
  + 0.01 * (depth + 1) + time_penalty.
```

The first future action is already included in `remaining_steps`; the priority also adds `depth + 1`, and the future step penalty changes with current expression size. This is a heuristic, not a consistent estimate of one declared path objective. See `runtime.cpp:430–442` and `controller.py:229–235`.

**Recommendation.** Version the objective semantics. Expose separate terminal-quality and work-penalized metrics. Either learn separate terminal-ratio and remaining-work outputs, or derive labels directly for the exact scheduler score. Preserve the current full objective as the experimental control until the revised contract wins timed comparisons. Do not simply switch to terminal-only training: that experiment already regressed.

### F3 — High: the cost head has a concrete expressivity limitation and a deployment shift

**Code finding.** In the selected width-zero model, output is linear in the concatenated features. Conditional state/target × operation interactions are added only to output 0, the benefit score (`controller.py:27–50`). The cost output remains additive. For actions sharing the same state, target and subset features, its relative operation cost is therefore an expression-independent offset. It cannot express, for example, that the factor-versus-expand cost ordering reverses between two polynomial structures.

The cost labels come from fresh per-sibling sessions (`controller_data.py:230–235`). Deployment uses search-local caches, queue delays and progressive checks. Predicting cold first-action time is not identical to predicting remaining admitted-result latency. The implementation already has one-sided handling of censored times (`controller.py:100–101`); censoring is **not** an absent feature.

**Reported result.** Freezing inference cost to a very small constant helped some development comparisons; all round-six matched objective arms use log2 cost `-30`. This means those runs do not demonstrate a useful learned cost model.

**Recommendation.** Begin with an operation-conditioned small cost model, compare it to a per-operation median and the current frozen-cost control, and measure calibration on the deployment runtime. Treat completion timeouts as lower bounds. Evaluate cost-head changes through timed search, not log-time MSE alone. Runtime prediction and censored observations are established concerns in [Hutter et al., Algorithm Runtime Prediction](https://arxiv.org/abs/1211.0906).

### F4 — High: supervision is narrow relative to live decisions and budget horizons

**Code finding.** The latest dataset identity uses 12-action panels, a five-second teacher allowance, 64 actions, depth eight, and eight candidate targets/subsets. `controller_data.py:188–203` chooses operation-diverse panels and divides a bounded continuation graph among them. The live scheduler may rank a much larger list under 0.1 or 1 second. Known values are bounded discoveries, not action-optimal values.

`arithmetic.py:143–144` deliberately leaves resource conditioning to the scheduler. Consequently the benefit prediction itself cannot distinguish a valuable long-horizon route from one useful within a few remaining milliseconds. It also lacks frontier context: what alternatives are already queued and what useful states have already been explored.

**Recommendation.** Capture live TRAIN candidate sets and decision-time resources, with bounded stratified labeling. Add multiple work horizons to graph labels before undertaking expensive time-horizon teachers. Compare resource-conditioned models with the current budget-independent control. Keep unseen/unresolved values masked; do not encode missing observations as failure.

### F5 — Medium/high: queued time penalties become stale; child expansion has unconditional precedence

**Code finding.** `runtime.cpp:440–472` computes the time penalty using remaining time at enqueue and stores an integer priority. Pending entries are not globally refreshed as the deadline approaches. `runtime.cpp:522` gives every new state a sentinel priority that causes immediate proposal expansion before ordinary pending actions. Lazy action execution therefore still eagerly enumerates each admitted child.

**Inference.** Either design could spend short budgets poorly, especially on wide expressions, but no causal runtime attribution was established in this audit.

**Recommendation.** Instrument enqueue time, pop time, proposal time and admitted improvement. Trial bounded queue refresh at coarse remaining-budget buckets, and incremental proposal expansion. Re-ranking only the current heap top is not generally sufficient to restore a globally correct order when all keys depend on time; compare complete bounded refresh with explicitly approximate alternatives. Charge every refresh and feature call to the same allowance.

### F6 — Medium/high: isolated incumbents are independently checked twice

**Code finding.** `search/native.py:70–88` checks an incumbent using `EndpointVerifier` and then invokes the supplied callback. The isolated worker callback in `learning/deadline.py:44–56` calls `verify` again before sending the same candidate. The second check uses the same checker implementation and deterministic sampling mechanism; it is not automatically a second independent verification method.

**Recommendation.** Profile this path, then pass an immutable, internally produced checked-incumbent record to the worker serializer. Retain exact local transformation checks and one full independent admission check; preserve the final check if the final endpoint differs. Bind any reused evidence to source, endpoint, domain, checker version and resource contract. Never accept a caller-provided `verified=True` flag. This is a focused performance opportunity, not justification to weaken verification.

### F7 — Medium: representation is lossy, but insufficient capacity has not been established

**Code finding.** Number digits are available, but `arithmetic.py:88,133–135` averages numeric and selected-term vectors. This can lose coefficient-to-monomial relationships and detailed term arrangement. The selected controller is conditional linear, not a general relational reasoner. It also refuses coefficients beyond 128 bits and more than 32 variables despite the symbolic engine supporting larger bounds.

**Reported result.** The current TRAIN alias probe found five identical feature pairs and zero conflicting pairs. Exact aliasing has not been demonstrated as the present bottleneck. Approximate collisions, relevant structural omissions and extrapolation failure remain open.

**Recommendation.** Measure label disagreement among nearby feature vectors and test coefficient/degree/variable-count extrapolation. Add the smallest structural feature that resolves demonstrated failures before comparing a small DAG or set encoder. The limits of aggregation motivate this diagnostic, not an automatic architecture replacement. See [Xu et al., How Powerful are Graph Neural Networks?](https://arxiv.org/abs/1810.00826).

### F8 — Medium: inverse imitation discards equivalent alternatives

**Code finding.** `inverse_control.py:66–85` selects one first action and writes one demonstration entry. The existing general `near_best` loss already distributes credit across acceptable known values, and imitation accepts a demonstration distribution. Therefore the missing piece is primarily collecting all demonstrated alternatives, not inventing an entirely new loss.

**Recommendation.** For each verified predecessor/successor pair, collect all catalogue actions that reach the same guarded successor and populate a multi-label demonstration. Keep equivalence-to-that-successor distinct from unrelated actions with similar terminal cost. Compare single-label and multi-label supervision with identical roots, updates and teacher work. This is directly motivated by [Shih, Learning to Unscramble](https://arxiv.org/html/2603.11164v2).

### F9 — Medium: selected traces cannot explain search losses

**Code finding.** `performance.py:21–97` carefully labels the loss inventory as causally unresolved. It replays successful selected paths and aggregates counters, but does not reconstruct all rejected, deferred and evicted actions. A final `max_actions` or `wall_time` reason describes termination, not why useful work was displaced.

**Recommendation.** Add bounded TRAIN-only event traces for proposals, guidance, queue selection, action outcomes, exact checks and incumbent admission. Record both winning and losing TRAIN runs. Controlled interventions should distinguish bad ranking, missing proposals, operation latency, checking latency, cache behavior and queue truncation.

### F10 — Medium: correctness and public behavior need entry-point consolidation

**Code finding.** Domain implication is gated on v3 (`actions/__init__.py:178`, `runtime.cpp:281,490`); default catalogue remains v1. Learned controllers reject non-default goals. Progressive native admission is disabled for required-form goals (`search/native.py:75`), and the isolated runner constructs `Goal()` internally. The deterministic parent adapter supports B2 only (`search/native.py:44`); learned pending search remains a separate runtime loop.

**Recommendation.** Document a supported-behavior matrix and extend only with matching regression coverage. Do not claim learned hard-form search, isolated required-form deadlines, or full parent consolidation today. Preserve v1/v2 trace replay, but consider a separately versioned safer public default after compatibility checks. Domain restrictions erased before construction still need an upstream held-input/guard API; a downstream simplifier cannot reconstruct them.

### F11 — Medium: objective quality needs secondary measures without moving the goalposts

**Code finding.** `measures.py` supports LeafCount, DAG size, term count and depth, but learned inference is qualified for the default goal. LeafCount does not penalize a huge integer more than a small integer. Strict improvement leaves equal-cost alternatives unresolved.

**Recommendation.** Retain LeafCount as the primary comparison measure. Add coefficient bits, DAG size, output growth and downstream operation counts as diagnostics. Trial an explicit lexicographic tie-breaker under a new contract; changing tie handling changes traces and can change search. A numerical-code cost objective should be a separate user goal, not silently folded into symbolic simplicity.

## 4. Literature: what transfers and what does not

These short summaries are sourced; the engineering adaptations in the following sections are proposals for this repository.

| Reference | Relevant evidence | Application and limitation |
|---|---|---|
| **R1. Shih (2026), [Learning to Unscramble](https://arxiv.org/html/2603.11164v2)**; preprint | Verified inverse trajectories, multi-label action targets, permutation-equivariant policies and search on dilogarithms/spinor-helicity expressions | Strong reason to test richer reverse supervision. Its domain and target-relative success measures do not establish a rational-macro runtime advantage |
| **R2. Chen & Tian (NeurIPS 2019), [Learning to Perform Local Rewriting for Combinatorial Optimization](https://arxiv.org/abs/1810.00337)** | NeuRewriter factors decisions into region and rule choices | Motivate target → operation → argument proposal scoring; its expression benchmark is not the present domain or checker |
| **R3. Ross, Gordon & Bagnell (AISTATS 2011), [DAgger](https://proceedings.mlr.press/v15/ross11a.html)** | Sequential imitation suffers when the learner visits states absent from demonstrations; aggregate labels on learner-induced states | Motivate TRAIN student-failure collection. WolfSymb's bounded teacher is not an optimal expert, so no DAgger guarantee is claimed |
| **R4. Orseau & Lelis (AAAI 2021), [Policy-Guided Heuristic Search with Guarantees](https://ojs.aaai.org/index.php/AAAI/article/view/17469)** | Combines policy and heuristic information to reduce search loss | Useful optional comparator for fixed target-quality tasks. Current clipped priorities, finite queues and wall-time costs do not inherit its guarantees |
| **R5. Hutter et al. (Artificial Intelligence 2014), [Algorithm Runtime Prediction: Methods & Evaluation](https://arxiv.org/abs/1211.0906)** | Runtime depends on instance/algorithm features; censored observations and feature cost matter | Motivate operation interactions, calibrated time estimates and explicit censored data. SAT/TSP/MIP results do not predict FLINT accuracy |
| **R6. Agarwal et al. (NeurIPS 2021), [Deep RL at the Edge of the Statistical Precipice](https://arxiv.org/abs/2108.13264)** | Point estimates with few runs can mislead; intervals, performance profiles and robust aggregates improve reporting | Use ancestry-clustered paired analysis and per-budget profiles. Seven reused clusters still cannot support strong generalization claims |
| **R7. Xu et al. (ICLR 2019), [How Powerful are Graph Neural Networks?](https://arxiv.org/abs/1810.00826)** | Aggregation determines what graph/multiset structures a model can distinguish | Motivate relational/aggregation diagnostics. Expressivity alone does not guarantee learned arithmetic or better search |
| **R8. Willsey et al. (POPL 2021), [egg: Fast and Extensible Equality Saturation](https://arxiv.org/abs/2004.03082)** | E-graphs compactly maintain equivalent expressions; rebuilding and analyses support efficient equality saturation | Consider a bounded polynomial teacher experiment. Resource growth, extraction, rational guards and global macros require separate engineering |
| **R9. Lample & Charton (ICLR 2020), [Deep Learning for Symbolic Mathematics](https://arxiv.org/abs/1912.01412)** | Symbolic task structure can generate large training corpora | Support deliberate generator design and distribution controls. Integration/ODE results do not show simplification speed or optimality |
| **R10. Dersy, Schwartz & Zhang (2022), [Simplifying Polylogarithms with Machine Learning](https://arxiv.org/abs/2206.04115)** | Studies RL and transformer approaches to identity selection in mathematical physics | Relevant to a later polylogarithm research track; scalar rational checking does not cover its branch/constant issues |
| **R11. Petruzzellis, Testolin & Sperduti (2025), [Learning neuro-symbolic convergent term rewriting systems](https://arxiv.org/abs/2507.19372)**; preprint | Modular architectures exploit rewriting structure and examine out-of-distribution generalization | Support modular experiments and extrapolation tests; the rational macro graph is not a convergent rewrite system |
| **R12. Bărbulescu et al. (2024), [Learned Graph Rewriting with Equality Saturation](https://arxiv.org/abs/2407.12794)**; preprint | Aurora combines learned guidance and equality saturation for relational query rewriting | Shows another possible scheduler family. Database latency claims should not be transferred to symbolic algebra |

The resulting preference is **checked action prediction plus bounded search**, with targeted supervised data and optional expert iteration. End-to-end expression generation can be a later candidate generator, but every result would still require exact/domain validation and a replayable explanation. There is no present reason to replace the checked action interface with an LLM.

## 5. Implementation plan

Estimates below are engineering effort for one developer familiar with the module, excluding long corpus acquisition and final compute campaigns. They are planning estimates, not promises. Complete P0–P3 before scaling architecture. Keep each experiment's full configuration and raw evidence; use one concise decision record rather than another overlapping roadmap.

### P0 — Establish one reproducible baseline and repair measurement semantics

**Priority:** immediate. **Effort:** 2–3 days. **Dependencies:** none.

1. Pin the parent snapshot, module source, native binary, dataset, checkpoint and runtime profile in one run manifest. Name baseline variants explicitly: legacy B2, audit-eager B2, audit-lazy B2, and learned audit-lazy. Never attribute a proposal-profile improvement to the network.
2. Add objective-specific metrics to `controller_training.py`: terminal regret, NS-2 work-penalized regret, corresponding prediction MSE, informative-panel accuracy, observed-label coverage and actual quantized selection. Preserve old names only as versioned historical fields.
3. Report diagnostics both on observed candidates and on the actual live choice. If the model selects an unresolved candidate, report unknown outcome rather than silently replacing it with the best known candidate.
4. Add compact event instrumentation in native search and the isolated runner. Use stable decision/action IDs, elapsed time, remaining allowance, queue size, cached/no-op status, outcome, check duration and incumbent admission time. Keep overlapping timer fields explicitly non-additive.
5. Quantify repeated incumbent checking from F6. Introduce a checked-record callback only if the profile justifies it; keep one independent checker and unchanged rejection/fallback semantics.
6. Rerun the existing development controls with randomized/interleaved arm order and repeated timing blocks. Retain the resident-v2 protocol; separately measure public cold starts and replacement-worker costs.

**Acceptance:** a synthetic metric fixture where terminal and work objectives disagree selects the intended metric; malformed/unbound checked records cannot bypass verification; fixed-work traces agree for instrumentation-only changes; every recorded wall-time comparison identifies whether loading, IPC and checking are included. This phase establishes measurement validity, not a neural-benefit claim.

### P1 — Expand TRAIN coverage through checked failure collection and broader mechanisms

**Priority:** highest research return. **Effort:** 4–7 days plus bounded teacher jobs. **Dependencies:** P0.

1. Run the frozen current controller and strongest deterministic profile on TRAIN roots. Select a stratified sample of losses, near-ties, wins and low-confidence decisions. Retain broad roots to avoid training only on difficult exceptions.
2. Record the first decision where productive alternatives are deferred or omitted, using offline teacher evidence where available. Also collect intermediate states actually visited by the student, including detours. This follows the motivation of [DAgger](https://proceedings.mlr.press/v15/ross11a.html); bounded labels remain explicitly best-known.
3. Allocate teacher work across deterministic best-first, uniform/PUCT exploration and checked short recipe paths. As an initial **proposed** allocation, use 50% of CPU time on failures, 25% on uniformly sampled roots and 25% on under-covered mechanisms. Record actual CPU consumed and unresolved work; revise this allocation only on TRAIN diagnostics.
4. Broaden owned constructors by independent mechanisms and their combinations: partial fractions followed by subset recombination, coefficient collection followed by Horner, numerator factoring with domain preservation, and nested cancellation with a necessary temporary expansion. Count a mechanism as independent only after ancestry review.
5. Add full available-action inventories to sampled TRAIN states, while labeling a bounded subset chosen across operations, targets, score quantiles and proposal stages. Store proposal recall against teacher paths. Increasing label depth cannot recover a useful action that was never proposed.
6. Add bounded-horizon graph targets for 1, 2, 4 and 8 future actions. Reuse checked graphs, but label graph-local minima and missing edges honestly. For each label store its actual continuation resources, teacher policy, observed coverage and exact/domain check identity.
7. Maintain the existing lineage and protected-key reservations. Supplement them with alpha-renamed structural fingerprints, coefficient-abstracted skeletons and exact rational equivalence keys. Skeleton matches are leakage warnings, not proof of equivalence; different skeletons do not prove independence.

**Initial scale target:** 5,000–10,000 informative TRAIN panels, then a learning-curve decision at roughly 1k/5k/10k. Aim to fulfill the existing 2,000 owned-TRAIN-input target and broaden beyond 16 TRAIN components. Do not aim for 100,000 panels until smaller tranches improve held-development search per teacher CPU-hour.

**Acceptance:** all admitted trajectories replay, all intermediate rows inherit their root partition, no protected material enters TRAIN, temporary-growth and multi-step coverage increase in several mechanisms, and ablations compare the same roots/updates. Report useful labels per CPU-hour and per new ancestry component, not only edge count.

### P2 — Build a meaningful reverse-supervision comparison

**Priority:** high, bounded experiment. **Effort:** 3–5 days. **Dependencies:** P1 data contracts.

The current 50 factor/expand controls cannot settle whether graph supervision is worth its cost. Extend `inverse_seeds.py` and `inverse_control.py`; do not discard them.

1. Introduce several explicitly reversible construction recipes using the existing legal actions. For each retained transition, enumerate and check at least one reverse action in the deployment catalogue. A transformation being algebraically valid does not imply that the bounded action generator exposes its inverse.
2. Keep construction provenance and the complete domain guard set. Reject a recipe if normalization erases the required predecessor structure or if reversal requires unproved extra conditions.
3. Gather all actions reaching the same predecessor/successor, rather than choosing one. Use the existing imitation distribution support for multi-label targets. This implements the transferable part of [Learning to Unscramble](https://arxiv.org/html/2603.11164v2), without assuming its reported solve rates transfer.
4. Separate easy one-step controls, depth-2–4 scrambles, depth-5–8 scrambles, and growth-requiring routes. Scramble length is not a lower bound on simplification difficulty; measure whether a cheap macro collapses the entire example in one step.
5. Compare inverse-only, graph-only and mixed supervision on the **same eligible roots**, matched architecture and updates. Add a second comparison matched on total teacher CPU, because equal examples and equal generation cost answer different questions.
6. Evaluate on natural computation mechanisms that were not generated by the scramble factory. Do not force natural roots into the reverse cohort when no verified inverse exists.

**Acceptance:** more than one independent reverse mechanism, measured inverse eligibility and catalogue coverage, preserved alternative-action masks, and a recorded data-efficiency decision. If inversion remains narrow or expensive, retain it as an auxiliary curriculum and prioritize failure gardens.

### P3 — Align labels, scheduler utility and operation costs

**Priority:** high. **Effort:** 4–6 days. **Dependencies:** P0; use P1 labels when available.

Keep the current work-penalized full controller as the fixed reference. Test changes one at a time.

1. Write a single mathematical contract for the queue score. One candidate is to predict `terminal_ratio = C(endpoint)/C(state)` and `remaining_steps` separately, then use

   ```text
   priority = C(state)/C(root) * predicted_terminal_ratio
            + lambda_steps * (depth_so_far + predicted_remaining_steps)
            + lambda_time * predicted_admission_cost / remaining_time.
   ```

   Define whether each prediction includes the selected action, avoid double counting, and attach a horizon to each target. This is still a heuristic estimate, not an admissible bound.
2. Learn actual B2-relative advantage only after obtaining checked B2 TRAIN references under the matching profile and resources. The current first-root-factor reference is not B2. Retain absolute terminal-quality labels for interpretability.
3. Give the cost head state × operation interactions, initially with the smallest conditional model. Compare cold-operation time, cache-aware incremental time, and end-to-end admission time as separate targets. Do not add them if their timers overlap.
4. Retain censoring. Fit a simple censored-time model or quantile model and compare calibration by operation, size, coefficient bits and cache status. Uncertainty intervals/quantiles must be validated; they are not real-time guarantees.
5. Trial decision-time budget features: remaining time bucket, remaining action/child allowance, depth and queue size. Keep immutable expression features cached; compute dynamic scheduler features at decision time.
6. Trial bounded priority refresh at budget bucket boundaries. Store predictions separately from the dynamic score so most refreshes need no network call. Record stale-order changes and refresh overhead.
7. Keep the stop output diagnostic. Its current label is action-level nonpositive observed benefit, not proof that the whole queue lacks an improvement. A global early-stop policy needs its own full-search targets and a regret experiment.

**Acceptance:** objective calculations agree between teacher, NumPy and native score fixtures; learned cost beats a simple cost baseline on relevant calibration slices; timed outcomes improve against the frozen-cost control without increasing verification failures. An offline loss improvement alone is insufficient.

### P4 — Reduce proposal and first-time no-op work

**Priority:** medium/high after profiling. **Effort:** 3–5 days. **Dependencies:** P0 and F5 evidence.

The audit profiles already cache no-ops and prioritize recent/large targets. Extend that work rather than reimplementing it.

1. Measure proposal count, proposal time, first-time identity rate, duplicate-child rate and useful-child rate per operation/target category.
2. Add only sound cheap applicability rules first, such as known constant numerator/denominator wrapper cases. A learned low score is grounds for deferral, not proof of a no-op. Resource failures remain retryable under a larger allowance.
3. Implement an incremental proposal iterator: root/recent targets and cheap primitives first, then bounded subset/variable proposals. Make its state resumable within one search. Compare identical full catalogues before experimenting with pruning.
4. Trial hierarchical scoring of target, operation and typed arguments, motivated by [NeuRewriter](https://arxiv.org/abs/1810.00337). Maintain a deterministic exploration quota and log candidate recall for verified teacher paths.
5. Retain attempted-action, distinct-child, queue-size, memory and wall-time bounds. Counting only distinct children would allow arbitrarily expensive no-op work; cached skips may be free in action count but still consume time.
6. Audit dependence on symbol names and canonical term ordering. Compare scores under reversible variable renamings and commutative reorderings, mapping action identities back before comparison.

**Acceptance:** fewer paid identity/duplicate operations at equal catalogue coverage, lower proposal latency, unchanged exact/domain/replay behavior, and improved anytime curves against both old and revised deterministic baselines. Report proposal improvements separately from learned ordering improvements.

### P5 — Conditional representation experiment

**Priority:** conditional. **Effort:** 5–8 days only if P1/P3 diagnostics justify it.

First run TRAIN-only memorization and nearest-neighbor disagreement diagnostics. Keep labels and optimization fixed while comparing the conditional linear model, width-32/64 variants and targeted feature additions. Increase updates based on convergence curves, not an arbitrary requirement to train a larger model.

If failures point to lost arithmetic structure, compare one compact relational model:

- Preserve DAG sharing, operator types, argument roles, integer sign/digits, exponent roles and symbol-incidence information.
- Use commutative aggregation for addition/multiplication, but preserve ordered roles for base/exponent and numerator/denominator semantics.
- Condition action embeddings on the actual target/subset/variable; include cheap syntactic overlap and degree information only when its cost is measured.
- Keep policy-sensitive form information separate from any semantic-invariance auxiliary representation. Equivalent expressions may require different next actions.
- Do not obtain child-cost features by executing every action before ranking it. If a bounded lookahead computes children, count its full cost and compare against a deterministic lookahead control.
- Compare full end-to-end latency, including encoding and batching, on 0.1-second requests before native deployment.

**Acceptance:** better fit on informative TRAIN failures, positive performance on held mechanisms, NumPy/native parity after integration, and a gain that survives feature/inference cost. A larger representation that only improves CE is not promoted.

### P6 — Independent evaluation and production integration

**Priority:** required before any claim or default change. **Effort:** 4–7 days plus corpus acquisition. **Dependencies:** selected candidate from earlier phases.

1. Treat the existing seven groups as development/regression data. Build a separate, reviewed confirmation cohort before tuning on it. A planning target of at least 30 independent held mechanism/workflow groups is useful, but **30 is not a statistical guarantee**; precision depends on effect size, dependence and variability.
2. Report generated-family, held-mechanism, size/coefficient extrapolation and eligible external-workflow results separately. Resolve external captures through bounded supported intermediates; zero statically admitted notebook inputs is an acquisition limitation, not an algorithm score.
3. Freeze one candidate, budgets, comparator profiles and acceptance criteria before confirmation. Use at least the governing three training seeds; five would be preferable if feasible. Timing repetitions are distinct from training seeds and distinct from independent ancestry groups.
4. Compare B0, strongest qualified deterministic B2, same-scheduler untrained model, same-scheduler trained model, frozen-cost/learned-cost pair and reserve-0/reserve-4 pair. Use B3 and larger offline search as diagnostic teachers, not equal-time wins unless their full costs are matched.
5. Repeat Mathematica comparisons on eligible validation/confirmation material with shared domain assumptions, identical output measure, explicit startup regime and comparable total-time accounting. Report unresolved/timeout cases without assigning the timed-out solver an artificial bad answer.
6. Complete learned pending-frontier parent integration only after deterministic adapter equivalence is retained. Test callbacks, queue behavior, limits, action identity, all-equal replacement, domains and no-model defaults. Retain the Python reference as a differential oracle.
7. Qualify a fresh pinned parent snapshot and ON/OFF wheels; then check the intended current parent revision. Record both instead of implying fixed-snapshot tests qualify unrelated parent edits.

**Acceptance:** existing NS-2 soundness, ablation and integration gates hold; a failed confirmation returns the candidate to research status. This plan does not lower the gate to match the small positive development intervals.

## 6. Evaluation contract

### 6.1 Primary and diagnostic metrics

Let `C_i^m(t)` be the complexity of the best **admitted and independently checked** incumbent for case `i`, method `m`, by time `t`. Use the supervisor admission clock in isolated tests. Unverified native improvements do not count as user-visible progress.

| Metric | Definition/use |
|---|---|
| Equal-time normalized difference | `(C_i^B2(T) - C_i^model(T)) / max(1, C_i(input))`; positive favors the model |
| Target attainment | Fraction reaching a predeclared checked best-known target by `T`; target is not called globally optimal |
| Time to B2 quality | First admission time at or below the paired B2 endpoint quality; unreached cases are right-censored |
| Anytime normalized cost | `(1/T) * integral_0^T C_i^m(t)/max(1,C_i(input)) dt`; lower is better |
| Work efficiency | Attempts, unique admitted children, identity/duplicate rate, effective path depth, useful proposals and verification overhead |
| Reliability | Exact/domain rejection, fallback, completed/unfinished worker, queue pruning, p50/p95/p99 latency and overrun |
| Coverage | Cases and independent groups, informative panels, action-label resolution, input size/degree/coefficient distributions |

Do not estimate speedup by dropping cases that never reach B2 quality. Report attainment curves and censored counts; use an appropriate censored-time summary if needed. If the median is not identifiable within the horizon, say so. Cases where the input already matches B2 quality should be identified separately rather than creating infinite speedups.

Aggregate paired results at the declared ancestry/workflow level, retain seed variation, and show per-group effects and strata alongside intervals. Use robust summaries and performance profiles as diagnostics, following the statistical motivation of [Agarwal et al.](https://arxiv.org/abs/2108.13264). A positive interval on repeatedly selected development arms is not confirmatory evidence.

### 6.2 Existing promotion requirements remain in force

Under [NS-2 §11](NEURAL_SIMPLIFIER_PLAN_V2.md), the neural ablation gate requires, at equal wall time including inference, either at least **10 percentage points** greater best-known-quality attainment or at least **3× lower median time** to B2 quality, with no stratum worse by more than **2 points**. The exact-check, domain-preservation and complete replay requirements remain mandatory. Mathematica headline claims have separate, stronger gates.

Budget grid for development: retain 0.1 and 1 second, then add selected 0.03, 0.3, 3 and 10 second points where application needs justify them. This is a proposed grid, not authorization to reinterpret already selected results. Keep fixed-work experiments for causal diagnosis and wall-time experiments for user benefit.

### 6.3 Tests that protect substantive behavior

Add tests when implementing the corresponding change:

1. Objective normalization across different current-state sizes, depth accounting, clipping, quantization and terminal-versus-work metric disagreement.
2. Exactly one independent admission path after callback consolidation; corrupted source/endpoint/domain identity rejected; late results never replace an earlier admitted incumbent.
3. Censored cost targets remain lower bounds; uncensored completed overruns remain measured times; unknown action values stay unknown.
4. Equivalent inverse alternatives are all credited without inventing labels for unexplored successors.
5. Budget-conditioned priority refresh and queue eviction preserve deterministic disabled behavior and bounded memory.
6. Rational domain cases including cancellation, newly introduced poles, repeated targets and retained intermediate guards; zero-budget behavior and inconclusive checks.
7. Whole-ancestry split inheritance across prefixes, reverse trajectories, equivalent forms and new registries.
8. Tiny generated corpus → labels → fit → exported checkpoint → native search → replay test, with explicit optional-ML-backend handling.
9. Parent ON/OFF packaging, unsupported model/goal fallbacks, hard-form behavior and Python/native differential traces.

Do not make correctness tests depend on noisy speedup assertions. Performance qualification is a separate experiment with recorded environment and uncertainty.

## 7. Optional research branches and stop rules

### Bounded equality saturation

Use [egg](https://arxiv.org/abs/2004.03082) as inspiration for a **teacher-only polynomial prototype** after the main work. Start with domain-safe identities, bounded nodes/time and exact extracted-result checks. Compare new best-known endpoints per CPU-second against the existing graph teacher. Rational cancellation needs nonzero guards; arbitrary whole-expression factorization is not simply a cheap local rewrite. E-graph saturation/extraction can also consume the budget. Stop if it adds no useful teacher headroom or complicates domain semantics disproportionately.

### Alternative search algorithms

After consistent value targets exist, test a policy/heuristic comparator inspired by [PHS](https://ojs.aaai.org/index.php/AAAI/article/view/17469) on fixed target-quality TRAIN tasks. Keep identical action spaces, checking and total budget. Do not start a general AlphaZero-style training project before comparing this and the improved existing queue.

### Relations, eta/MZV and polylogarithms

Revisit the NS-2 pivot rule using valid scalar headroom evidence. The current Mathematica results do not justify declaring D1 solved. A later domain experiment should begin with an exact action/checker contract and a small demonstrably hard corpus. [Dersy et al.](https://arxiv.org/abs/2206.04115) makes polylogarithm identity search a relevant direction, but branch choices, constants and analytic continuation require domain-specific treatment. Do not expand the rational checker by merely accepting extra node kinds.

### Stop rules

- If broader data yields no headroom over the strengthened deterministic baseline, invest in deterministic simplification and reconsider the domain rather than escalating model size.
- If offline oracle scheduling cannot exploit a family's headroom within the live catalogue, improve proposal coverage/actions before learning another ranker.
- If larger models improve offline fit but lose after inference overhead, keep the small controller and improve features or scheduling.
- If reverse generation remains a one-mechanism shortcut, report it as a limited control.
- If confirmation fails, preserve the negative result and leave defaults unchanged.

## 8. Concrete work order and deliverables

| Order | Deliverable | Main files | Decision enabled |
|---|---|---|---|
| 1 | Objective-correct metrics and bounded decision telemetry | `learning/controller_training.py`, `learning/performance.py`, `cpp/neural/runtime.cpp` | Whether poor labels, proposals or time allocation explain losses |
| 2 | Profiled checked-incumbent handoff | `search/native.py`, `learning/deadline.py` | Whether redundant checking materially consumes short budgets |
| 3 | Broader TRAIN failure/coverage tranche and horizon labels | `data/owned_curriculum.py`, `learning/controller_data.py`, `learning/teacher_continuations.py`, `learning/graph_views.py` | Whether useful new supervision improves search |
| 4 | Multi-mechanism inverse and multi-label controls | `learning/inverse_seeds.py`, `learning/inverse_control.py`, `learning/controller.py` | Whether reverse supervision is a better use of teacher compute |
| 5 | Consistent priority and conditional calibrated cost model | `learning/controller.py`, `learning/arithmetic.py`, `cpp/neural/controller.cpp`, `cpp/neural/runtime.cpp` | Whether budget-aware scheduling adds value |
| 6 | Profile-driven incremental proposals | `actions/__init__.py`, `cpp/neural/runtime.cpp` | Whether more productive actions fit inside the same allowance |
| 7 | Conditional small relational encoder experiment | `learning/relational.py`, `learning/relational_training.py`, native feature/inference code | Whether representation is the remaining limitation |
| 8 | Frozen independent confirmation and learned parent adapter | evaluation scripts, `search/native.py`, `cpp/neural/kernel_bridge.hpp`, parent strategy hooks | Whether a qualified optional release or promotion is justified |

For each deliverable, retain one machine-readable manifest, the necessary raw observations/traces and one short decision entry stating the hypothesis, matched controls, result and next action. Preserve historical provenance, but consolidate active entry points instead of creating another campaign script for every ablation.

The immediate next implementation should be **P0 measurement/objective alignment followed by P1 TRAIN failure coverage**. Keep the round-six work-penalized controller and opt-in reserve-four scheduler as reference arms. The project has progressed far enough that the next useful question is which controlled change produces independent end-to-end benefit, not whether a neural model can be connected to the search.

### Implementation addendum — 25 October 2026

Add the user's **deterministic-first, neural-on-plateau** proposal to the active
work list. [Round fifteen](PERFORMANCE_ROUND_15.md) implements one native search
that starts with B2 ordering, then re-ranks untried actions after checked progress
stalls. It retains the incumbent, frontier, caches and original remaining budget.
Compare it against B2 and neural-from-start, including a non-triggering control,
before promotion. This complements the round-fourteen tasks of reusing proposal
work, bounding expensive attempts and gathering budget-specific preferences;
those tasks remain open. The current selected research checkpoint is round seven.

### Optimization addendum — 25 October 2026

The user's optimization framing makes the product objective explicit: minimize
the cost of the best feasible, independently checked equivalent expression found
within the allowance. Transformation count is a resource constraint; a longer
route can reach a better representation. Computation selection should eventually
condition on the incumbent, frontier and remaining budget, rather than treating
every promising transformation as equally worth finishing.

[Round seventeen](PERFORMANCE_ROUND_17.md) implements bounded deferral and one
larger retry after alternatives have run. This addresses round sixteen's
action-matched lost work before another model fit. It retains all original
constraints, default behavior and the current NS-2 supervised reference.
The document connects the intervention to anytime search, rational computation
selection, learned local rewriting and equality saturation, and records gates
for reachability, checked timed quality and future budget-aware supervision.

### Plateau learning addendum — 25 October 2026

The user proposes learning shortcuts from B2's delayed breakthroughs.
[Round eighteen](PERFORMANCE_ROUND_18.md) implements that data source, preserving
the actual frontier branch, typed actions, guards, exact replay and independent
checks. The first pilot exposes weak ranks, fresh-root target exclusions, and a
loss of useful supervision when every teacher continuation times out.

An optional one-sided witness loss now preserves verified feasible cost bounds
from censored teachers without labeling unknown alternatives bad. A small
matched fit shows local one-second improvements on fitting decisions, with a
short-budget regression and no transfer evidence. The selected model remains
unchanged. Prioritize longer/growth bridges and actual-frontier candidate
correspondence, then matched TRAIN-component transfer. Denominator memoization
preserves fixed-work behaviour but fails its checked-quality gate; no default
change. Typed deterministic bridge recipes and parallel portfolios remain
competitors, with explicit compute accounting.

### Staged transfer experiment — 25 October 2026

[Round nineteen](PERFORMANCE_ROUND_19.md) turns the plateau pilot's failures into
ordered gates: recover actual-frontier candidate correspondence, collect later
multi-step/growth continuations, test deterministic v3 bridge recipes, then run
matched witness-loss transfer experiments. Freeze ancestry-complete inner
partitions within TRAIN before new labels. Use paired scratch initializations
for unseen-component claims; round-seven warm starts remain diagnostic because
that model already saw TRAIN components. Require online oracle headroom on fit
components before fitting, and full root-to-result timing for solver claims.

The plan and artifact-pinned manifest are staged only. No new jobs, model
selection, public defaults, outer validation or frozen-test access are authorized
by a successful fitting-state result. Parallel portfolios remain a later
two-worker comparison with deterministic compute controls.

### Candidate correspondence result — 25 October 2026

[Round nineteen](PERFORMANCE_ROUND_19.md) implements bounded native candidate
context capture, recent-target enumeration and context-aware teacher panels.
All nine inspected bridge panels match, with 27 checked creation steps and
1,524 observed action-ID matches. The earlier three exclusions came from using
a legacy fresh catalogue while searching with audit-lazy, rather than missing
recent targets. Additional ancestral teacher guards require explicit action-ID
rebinding on three bridges. This corrects the pilot diagnosis; it supplies no
new timed quality or transfer evidence. Defaults and selected weights remain
unchanged. Freeze ancestry-complete inner TRAIN partitions before new route
labels, then proceed to the bounded longer/growth bridge preflight.

### Ancestry and curriculum result — 25 October 2026

[Round nineteen's first collection](PERFORMANCE_ROUND_19.md) freezes 12 fitting
and four inner-transfer groups before new labels. This reserves 34 of the 47 old
witness bounds; only 13 may enter fitting. A fit-only twelve-root batch produces
four checked witnesses, including two three-action routes to better endpoints,
but only two ancestry groups and no temporary growth. The curriculum gate fails.

Eight inputs already improve without a qualifying delayed breakthrough, so
collecting more of the same plateau observations is unlikely to solve the
coverage shortage. Retain the richer witnesses, keep the second batch unused,
and audit harder authored constructions for v3 replay, provenance and overlap
with the frozen groups. No threshold relaxation, model fit, outer validation or
promotion follows this pilot.

### Growth witnesses and conditional routing — 25 October 2026

[Round nineteen's complementary source audit](PERFORMANCE_ROUND_19.md) excludes
the historical authored source from this experiment: its connected 436-record
TRAIN component shares a Cramer construction with global validation, while the
other 64 records already retain validation roles. Existing fit-only graphs
instead provide fifteen freshly checked growth paths across five old ancestry
groups, without copying a graph corpus.

The unchanged selected model beats B2 on average in a small familiar fitting-state
diagnostic, with retained losses: 4/9/2 short and 5/7/3 long. Twelve of fifteen
queries already occurred explicitly in training. Forced known routes regress
against the matched long-budget control. This supports collecting feasible
bounds and stronger action-conditioned alternatives rather than treating a
finite-graph path as an exact optimal policy target. Next refresh the bounds,
admit their checks, and confirm on fresh fit instances with matched seeds and
budgets. The original curriculum, independent transfer and promotion gates remain
open; no new model is trained or selected by this result.

### Action-conditioned bound refresh — 25 October 2026

[Round nineteen](PERFORMANCE_ROUND_19.md) now compiles the stronger live traces
into 40 source/first-action bounds backed by 42 checked paths. Terminal and
work-penalized values may use different witnesses; eight old first-action bounds
strengthen. Unexecuted choices stay unknown, and only the optional one-sided
value loss consumes these targets. The common loader checks proof artifacts
before reading the bound view. Native feature parity and NumPy/MLX loss/gradient
checks pass without an optimizer update.

This completes the target-refresh step. Fresh fit-instance confirmation and
resolved anchors remain necessary before a matched learning experiment; the
fifteen familiar states add no independent ancestry coverage or promotion evidence.

### Fresh-instance routing diagnosis — 25 October 2026

[Round nineteen's fresh-instance receipt](../reports/round19_fresh_confirmation.json)
now covers two unused inputs in each of twelve frozen fit groups and all three
selected checkpoint seeds. The initial capped comparison has one explicitly
censored lost B2 observation. A separate higher-ceiling sensitivity completes
144 paired comparisons: mean gains persist at +2.09% (0.1 s) and +1.04% (1 s),
but both component-clustered intervals include zero. These are familiar ancestry
groups, and the sensitivity uses the already inspected cohort; neither provides
independent transfer or establishes overall neural advantage.

The evidence narrows the next intervention to route supervision: poles and
sensitivity benefit, while HMM, elimination and partition-function continuations
need checked sibling alternatives, including merge-then-collect paths. Preserve
positive controls and breadth, combine feasible bounds with resolved anchors,
and require the existing curriculum gate before matched scratch training. The
24 confirmation inputs remain evaluation-only. No optimizer update, larger model
or promotion follows this diagnostic result. Tests pass 720 ON / 581 OFF, with
139 optional OFF skips; native code remains unchanged.

### Mixed-teacher data diagnosis — 25 October 2026

The [second fit batch](../reports/round19_targeted_routes.json) adds 38 checked
routes across ten groups and 71 resolved equal-budget sibling observations,
61 multistep. All four observed growth routes come from the unchanged neural
teacher; three reach smaller endpoints than the longer B2 teacher on inspected
fit roots. A B2-only breakthrough filter misses precisely this complementary
data. Its original curriculum gate remains failed; no fit or promotion runs.

The next protocol should derive prefix decisions from admitted mixed-teacher
paths, retaining actual resource bounds, catalogue context and unknown masks.
It must audit teacher ancestry: R7 saw the inner transfer groups before they
were reserved, so its targets and nominations remain engineering diagnostics.
Clean transfer needs deterministic-only data selection or a learned teacher
trained exclusively on the frozen fit groups; a scratch student is insufficient
by itself. The existing 12/4 partition and 24 evaluation-only confirmations stay
fixed. Native feature/loss/gradient checks and fresh replay of 17,275 new anchor
edges pass; tests pass 724 ON / 583 OFF with 141 skips.

### Checked prefix supervision and teacher isolation — 25 October 2026

The [prefix receipt](../reports/round20_prefix_supervision.json) now records two
64-panel views from the same twenty fit roots: deterministic-only and mixed
engineering teachers. Recent-target catalogues and cropped path horizons bind
every first move. The strict loader accepts deterministic teacher ancestry and
rejects 41 legacy-derived mixed panels, preserving nomination ancestry even
where a B2 witness wins. Prefixes are not new independent families or historical
search resumes.

The views provide 33/32 resolved sibling observations, 27/28 multistep. All
1,608 native feature rows, NumPy/MLX losses/gradients and 16,668 fresh anchor-edge
replays pass. Three mixed finite-teacher point targets are weaker than admitted
route bounds; deterministic overlaps are consistent. Freeze a small clean
scratch-learning diagnostic next, using fit-root holdouts; reconcile mixed value
targets before fitting them. No optimizer update or promotion runs, no transfer
advantage is established, and the original failed gate remains failed. Tests
pass 727 ON / 584 OFF with 143 optional skips.

### Clean scratch-learning diagnostic — 25 October 2026

[Six scratch fits](../reports/round20_clean_fit.json) now compare floor weights
zero/one across three paired seeds, with 15 fitting and five held roots inside
fit ancestry. The floor term improves mean held best-known NS2 ranking regret
from 0.02694 to 0.01519, but constant scores remain better at 0.00500 on just
four resolved holdout panels. Return calibration improves; ranking does not yet
beat the frozen trivial baseline. Diagnostic checkpoints cannot guide search,
and the result establishes no solver or independent-transfer advantage.

One HMM collect-versus-denominator-expansion decision drives 89% of remaining
floor-arm regret. There are no resolved `den(expand)` fitting examples, despite
two `num(expand)` examples. The next controlled intervention is fitting-only
typed-operation contrast coverage, preserving the inspected holdout and original
negative result, before architecture enlargement. All 5,472 prediction parity
rows, exact resume and frozen-head checks pass; tests pass 729 ON / 585 OFF,
with 144 optional skips. The selected runtime policy and original failed gates
remain unchanged.

### Focused typed-operation coverage follow-up — 25 October 2026

The [matched coverage receipt](../reports/round20_typed_coverage.json) adds three
fitting-only contrasts on two existing states: polynomial and rational operand
roles for HMM denominator expansion, plus another-family counterpart. Nine new
sibling returns resolve. Six scratch fits compare identical new inputs with the
new return labels hidden or visible, preserving the original root assignments
and twenty-epoch schedule. Mean held NS2 ranking regret improves
**0.02361 to 0.00333**, in all three seeds; the constant baseline is 0.00500.
All visible-label models repair the HMM choice. Other informative decisions are
unchanged, and positive-floor shortfall is slightly worse.

This supports typed-operation/operand coverage as a targeted intervention,
without establishing an independent learning or solver advantage: the same four
resolved holdout panels had already been inspected. Do not tune further on those
panels. Freeze systematic fitting-only contrast acquisition next, covering both
successful and inferior continuations, then check a final recipe on fresh root
instances before opening ancestry-transfer groups. Search integration requires
its own equal-wall-time native B2/hybrid comparison. All 1,598 new edges, 68
sampled modular checks and 5,688 prediction rows pass; tests pass 733 ON / 588
OFF, with 145 skips. Diagnostic checkpoints remain ineligible for search, the
selected runtime model is unchanged and original failed gates remain failed.

### Systematic coverage and prospective instance check — 26 October 2026

The [new receipt](../reports/round21_contrast_coverage.json) tests the coverage
hypothesis beyond the inspected HMM panel. Twenty-four fitting-only queries
produce 54 new resolved returns across eighteen typed combinations. Six matched
scratch fits exclude old held tensors and pin final models before opening a
prospective 23-input cohort from twelve familiar fitting ancestry groups.
Twenty-one panels / 83 actions resolve; shortages and censoring remain visible.

Visible labels reduce mean fresh ranking regret **0.10937 to 0.03401** in every
paired seed, but constant scores remain better at 0.02978. The declared local
gate fails and component-clustered confidence intervals include zero. This
supports a useful data intervention without establishing a general learning,
template-transfer or solver advantage. Annuity and discrete-correlation errors
are repaired; two Cayley–Bézout inputs account for 80.3% of remaining regret.
They require opposite root/numerator-factoring choices, and the fitting family
has no resolved numerator-factoring point example.

Next balance **family-specific action pairs and ranking reversals**, not only
globally rare typed operations. Require a successful held-free fitting probe
before another fresh cohort. The new cohort stays permanently evaluation-only,
with default training-loader rejection; normal training still requires
independent validation and diagnostic checkpoints cannot enter search. All
26,960 graph replays, 1,359 sampled modular checks and 7,272 prediction rows
pass. Tests: 737 ON / 591 OFF, 146 skips. No runtime checkpoint change,
production promotion or reinterpretation of earlier failed gates.

### Fitting reversals and mechanism coverage — 26 October 2026

[Two held-free probes](../reports/round22_factoring_probes.json) now generate
forty checked factoring/representation moves from five states of two existing
Cayley–Bézout roots. Both eight-panel admitted sets have four root-factor wins,
four near ties and no numerator-factor win on the score grid. First-pass
models and matched controls already fit at 0.005 regret; the representation
pass skips training on its direction-coverage failure. Neither data gate passes.
These probes do not justify a larger encoder or establish model improvement.

The new metadata-only mechanism audit exposes a missing distinction: both
fitting roots are non-nested linear elimination, while the retired failing
inputs are nested elimination and coordinate pullback. Only 17/23 previous
cohort records have a component observed in actual fitting and 11/23 a matching
declared mechanism, despite membership in the frozen inner-fit ancestry set.
No old score or partition is changed, and no evaluation expression is reopened.

Prioritize mathematical-constructor diversity before more equivalent forms of
the same roots. Twelve unused owned candidate instances are staged, six per
missing mechanism, pending protected-key rescreening and fitting admission.
Require opposite useful action directions and held-free fitting adequacy before
another evaluation cohort. All 6,934 graph replays, forty construction replays,
355 selected modular checks and 6,768 prediction rows pass. Tests pass 745 ON /
595 OFF, with 150 skips. Runtime policy and previous failed gates remain unchanged.

### Admitted mechanisms and action-location correction — 26 October 2026

[Twelve roots](../reports/round23_mechanism_training.json) now pass current-runtime
rescreening and explicit same-constructor fitting admission without changing
original assignments. The root-only probe still lacks numerator wins. Archived
action metadata reveals the probe's additional limitation: the useful numerator
action targeted a proper subexpression. Keep the failed root-only result rather
than inferring that the missing mechanisms contain no useful numerator action.

The corrected, frozen local-target pass supplies 25 panels / 89 resolved returns
with eight numerator wins and eight root wins, each direction spanning four
mathematical roots. Root factoring and three matched local-operation controls
separate action choice from location. Six scratch fits use the same inputs and
mechanism-uniform sampler. Added labels improve known-only fitting regret
0.13714 to 0.03698 (73.0%), but the visible-label seeds score 0.01118 / 0 / 0.09975:
the all-seed fitting gate fails while retention passes. Unknown choices remain
reported, and no held generalization or solver comparison is run.

One actual seed fits the observed ranking table; the exact linear pair design
also fits the twenty pair constraints to 2.14e-9 residual. Test initialization
and optimization stability next, before a larger encoder or another evaluation
cohort. All 22,857 graph replays, 1,108 sampled modular checks, 136 native feature
rows and 9,216 prediction rows pass. Tests: 753 ON / 601 OFF, 152 skips. All
checkpoints remain diagnostic-only, the runtime policy is unchanged and earlier
failed gates stay failed.

### Local fitting stability before new validation — 26 October 2026

[Two controlled fitting ablations](../reports/round24_training_stability.json)
now pass the previously frozen all-seed mean-regret and retention tolerance
with zero benefit-head initialization and uniformly permuted complete epochs.
The final regrets are 0.00250 / 0.00367 / 0.00367. Initialization alone fails at
0.05746 / 0 / 0 and remains reported. Both studies use the same 103-panel
fitting data, loss, architecture, twenty epochs and 260 updates per model;
fresh references reproduce their prior weights exactly.

Each final case receives twenty visits, versus 6–76 under the weighted
replacement reference. This changes weighting and replacement together;
their individual effects are not isolated. The sequential fitting-driven
recipe is not an independent validation result. Residual mistakes and unknown
live choices remain. The original curriculum, transfer and production gates
are unchanged.

Freeze all three final diagnostic checkpoints and the recipe before unused-root
validation, reporting mechanism/size coverage and paired baselines. Do not
deploy a winning seed or reopen retired cohorts. All 18,432 prediction parity
rows, sampler/RNG and exact resume checks pass. Tests: 760 ON / 604 OFF,
156 skips. Runtime policy and training defaults remain unchanged.
