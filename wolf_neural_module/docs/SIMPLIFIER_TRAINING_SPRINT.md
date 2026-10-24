# Simplification training campaign: 23 October–20 November 2026

Deliver a measured small learned simplifier first. Preserve symbolic
antiderivatives as a future task, through explicit goals, domain conditions,
designated-variable features and replayable traces. Do not add integration
rules or train on notebook expressions in this campaign.

## 24 October revision: informative representations and a cheap learned scheduler

Prioritize this experiment sequence over collecting more examples for the
unchanged encoder. Retain ns-s and its completed runs as controls. These are
research alternatives; NS-2 scope, exact-operation trust, explicit model selection
and promotion gates remain in force. The dated schedule below is a work plan,
not a background job.

### Priority follow-through — 24 October

**Stronger-teacher round completed.** [Discovery receipt](../reports/strong_teacher.json)
and [training/check receipt](../reports/strong_teacher_checkpoint.json): 24
outcome-unfiltered TRAIN seeds, selected by ancestry round robin with larger
inputs first, span 157–8,813 leaves (median 1,140). Native B2, seeded B3 and
the existing NumPy ns-s search each receive two seconds, 8,192 actions and
depth 16. The student catalogue remains four targets/four subset proposals.
All 72 observations replay with construction guards preserved; ten ns-s runs
fall back (eight encoder-bound failures, two inference deadline failures).
No new search implementation was introduced.

Known checked paths beat the short native B2 reference on **9/24 inputs at
0.1 seconds and 6/24 at one second**, including a 6,874→288-leaf path versus
B2's 326 leaves. Offline discovery/selection is excluded from that replay time;
these are conditional TRAIN headroom measurements. Native B2/B3 supplied the
selected improvements; this run does not establish an ns-s teacher advantage.

The accepted paths supply **48 train-only prefix queries**, with full source
provenance and replayable continuations. A teacher's next action is included in
its candidate panel, and following its continuation spends that sibling's
ordinary action, state, depth and time allowance before native B2 resumes.
Other siblings keep the same configured allowances; these are best-known
feasible endpoints, not proofs that unvisited alternatives are bad. All edges
receive local exact checks, every admitted endpoint receives eight independent
guarded checks, and the deterministic modular sample is retained. The 27 affected
families were audited again with no disagreement or quarantine.

The new shared-store tensor view is `local/controller-strong-teacher-v8`:
**282 train / 12 unchanged validation queries**. Three width-32 controllers at
`local/controller-strong-models-v8/seed-{0,1,2}/best` trained with the existing
early-stopping protocol. Their selected validation CE is **1.9002 / 1.8839 /
1.7721**, against uniform **1.7580**: all fail that individual gate. All 36 held
candidate panels (216 action rows) pass NumPy/native float32 parity and golden
ranking checks. The [equal-allowance pilot](../reports/controller_strong_teacher.json)
is **0 wins / 108 ties / 0 losses** versus native B2 across three seeds and
0.1/1/10-second profiles. This resident-model pilot reports overruns and retains
the previous three ancestry groups; it is not a strict isolated-deadline or
generalization claim. **No promotion.**

The increment passes **458 module tests ON; 403 / 55 optional skips OFF** on
the previously qualified staged binaries at parent `04c1f1d`. C++ and parent
interfaces were unchanged; earlier native/parent/sanitizer evidence is retained,
not rerun or relabeled. Expression-bearing discovery observations remain local;
the published receipt links their hashes.

Reproduce the discovery at source checkpoint `c9a87b5` using
`scripts/strong_teacher_campaign.py`; continuation preparation is implemented in
`scripts/strong_teacher_training.py`, then use `scripts/controller_campaign.py`
(`train` / `compare`) and `scripts/strong_teacher_receipt.py`. Completed local
jobs retain their original source hashes; changed jobs require fresh directories.

**Next priority:** build independent reversible construction families, reserving
whole validation families before solver outcomes are observed. This addresses
the inverse-control shortage and supplies a predeclared deeper validation
cohort. Diagnose action-ranking regret separately from probability calibration;
the new headroom has not yet become a controller gain. Do not scale the current
model or collect more copies of the same easy seeds. Parent consolidation still
requires the five behavioral contracts below.

The [priority receipt](../reports/search_priority_checkpoint.json) records the
next experiments and their negative results. Frozen test expressions remain
closed. These pilots extend the engineering checkpoint below; they do not
complete the original scale, admission or promotion gates.

| Priority | Implemented and measured | Decision |
|---|---|---|
| Oracle headroom | [36 queries](../reports/search_headroom.json), 24 train / 12 validation; shortest paths inside observed checked graphs, live-catalogue membership, native primitive replay and eight guarded independent points | One training path beats B2 within the same 0.1-second / 512-action allowance; no held path does. Offline path discovery is excluded explicitly and is not deployable speed or a global ceiling |
| Sensitive evaluation | [18 outcome-unfiltered validation inputs](../reports/search_sensitivity.json), six templates / four registered ancestry groups, all three size strata (138–5,605 leaves); 0.1/1/10 seconds with 100,000-action / 4,096-state safety caps; supervisor-admitted anytime area, retrospective checked targets, censored target times, depth and stop reasons | Pinned seed 0: 0 wins / 54 ties / 0 losses versus B2. Larger allowances explore thousands of actions, but still show no final-quality benefit. This is broader validation, not a frozen three-seed headline run |
| Mine strategies and select regions | [24 train-mined, replay-qualified patterns](../reports/mined_strategies.json), each 2–4 ordinary typed actions, root/subtree targeting, dynamic argument instantiation and bounded beam/candidate selection; safe portfolio selector and region scorer | Offline oracle beats B2 on 1/16 train inputs. Deterministic portfolio versus B2: 4 wins / 14 ties / 6 losses. Learned portfolio/region selection versus the same deterministic library: 0 / 20 / 4. Retain as research; no promotion |
| Matched old-model control | [231 train / 12 validation frames](../reports/matched_controls.json), identical panels, labels, loss, shuffled batches and 87 optimizer updates for both arithmetic controller and old ns-s, seeds 0/1/2; semantic auxiliary disabled in both | Old ns-s selects better best-known actions: mean arithmetic advantage −0.0469, ancestry-clustered interval [−0.1004, −0.0144], three groups. Its probability CE is worse. This separates ranking from calibration; it does not establish search benefit or justify scaling |
| Inverse-scramble control | Reverse-path eligibility, exact forward/reverse replay, guard compatibility and tensor-view construction implemented | 21 eligible train frames / zero eligible validation frames. Comparison not run; no reverse-path or partition requirement weakened |
| Parent integration foundation | Fresh ON/OFF builds at isolated parent snapshot `04c1f1d`; asserted import paths, binary hashes and optional-feature state; [behavioral contract probes](../reports/search_integration_contract.json) | Parent tests: 726 passing / one skip each. Module: 453 passing ON; 402 / 51 optional skips OFF. Native tests: 172 assertions / eight cases. Five contract gaps still prevent search consolidation |

The oracle harness now hashes each immutable source/target/variable once per
state and uses the same checked native primitives as B2. It charges enumeration,
metadata, independent checks and serialization to replay time. It retains an
explicit distinction between a better graph endpoint and a path that actually
fits the requested allowance. Timing-dependent headroom observations remain
separate from graph reachability and exact checks.

Mined patterns contain no executable code, literal symbol names or frozen term
indices. Each operation is instantiated from the live typed catalogue; numerical
arguments, subsets and variables remain ordinary replayable actions. Primitive
actions, growth, depth, expansions and checking share the portfolio's allowance.
Discovery and selector fitting use TRAIN only. All source graphs remain in the
existing expression store; architecture/control tensors are derived views.

The old ns-s architecture retains its original heads: global stop is broadcast
over candidate actions and its categorical value head is unused for this common
loss. Three source frames exceed the old encoder bounds and are excluded from
both comparison arms. Checkpoint-selection update counts are reported separately
from the actual equal training budgets. Allocator peaks are cumulative device
metrics, not isolated total process memory.

The parent no-model gate is clean for the fixed snapshot above. Earlier parent
runs used an interpreter whose editable-install finder intercepted `PYTHONPATH`;
they are not valid isolated ON/OFF evidence and are superseded. The research
interpreter used for module tests and learning loaded its intended binaries.
The new parent checks assert package path, extension hash and feature state.
Concurrent parent tensor changes were excluded from the snapshot. Module C++ is
unchanged; prior sanitizer evidence is retained, not claimed as a sanitizer run
on this newer parent snapshot.

Production search convergence remains gated on preserving all equal-occurrence
replacement, quotient/coefficient wrappers, zero/tiny and action/depth budgets,
empty-catalogue semantics, domains and completeness/optimality metadata. The
probe demonstrates incompatibilities rather than installing a behavior-changing
adapter. See the [upstream contract](UPSTREAM_REQUESTS.md#search-convergence-contract).

Reproduce via `scripts/search_headroom.py` (`headroom` / `sensitivity`),
`scripts/mined_recipe_campaign.py`, `learning.control_views` and
`scripts/matched_control_campaign.py`; consolidate with
`scripts/search_priority_receipt.py`. Completed job configurations and local
artifacts are pinned; changed sources/configurations require fresh job directories.

### Implementation checkpoint — 24 October

The revision below now has executable implementations and bounded pilots. The
[implementation receipt](../reports/controller_implementation.json) pins sources,
checkpoints, data, numerical parity and verification logs. This is an engineering
checkpoint, not a completed Phase C scale gate or a production promotion.

- **Arithmetic inputs:** `arithmetic-relations/4` preserves exact bounded rational
  coefficient digits, variable incidence, relational triangles and designated
  variable roles. Typed candidate features include selected/complement terms and
  numerator/denominator context. Both diagnostic aliases now separate; golden
  feature and symbol-renaming tests cover the change. Unsupported feature sizes
  fail explicitly rather than silently collapsing values.
- **Cheap native control:** `arithmetic-controller/2` is a 13,827-parameter MLP,
  including its training-only semantic projection. Its benefit, operation-time
  and stop outputs rank candidates inside the existing native B2 loop. B2 stays
  the default. Amortized scheduling and common action-identity caching bound
  overhead; linear and width-64 controls remain available. Native runtime 0.2.3
  has no Python or ML framework dependency and dynamically links FLINT.
- **Checked supervision:** matched sibling teachers spend the same total action
  allowance on each chosen action plus its continuation. Pairwise, soft-CE,
  NS-2-cost and first-root-factor-advantage objectives are implemented; unknown
  continuations/reference values are masked. A shared semantic auxiliary learns
  from checked equal pairs and independently separated negatives, while raw form
  features remain available to the policy. It supplies no equality certificate.
- **Cheap original data:** the corrected contrast factory proposes 200 original
  arithmetic/structure contrasts. One shared garden stores expressions, with
  immutable feature views and lineage-aware partitions. The current view admits
  234 training and 12 validation frames across three held ancestry components.
  Complete construction guards survive cancellation and all accepted edges and
  endpoints retain their separate exact/independent/modular checks.
  The shared store now has 3,867 states and 57,234 replayed edges across 455
  family/query views; these views are not 455 independent construction families.
  The audit found zero quarantines or unchecked edges. The expanded training
  view's auxiliary pairs comprise 132 checked equal, 141 independently separated
  and 22 masked pairs.
- **Expert iteration:** a training-only student-failure round adds 49 frames at
  twice the teacher action allowance and depth 12. Three new models were trained
  on 283 training frames; the 12 validation frames are unchanged. Safe checkpoint
  formats retain optimizer, RNG and sampler state. All six main/retrained models
  pass NumPy/MLX/C++ tolerance checks and 216/216 real-panel golden rankings.
- **Geometry and recipes:** a sparse typed relational prototype (29,891 weights)
  has a capacity-matched 27,651-weight control and three-seed paired pilot. Twelve
  replayable recipes have a deterministic portfolio control and a learned
  expression-by-recipe selector. Train-only recipe oracle headroom was positive
  on 2/16 inputs, allowing the selector pilot. Neither experiment establishes a
  deployable advantage; the sparse model is not deployed natively.
- **Deadline accounting:** isolated workers publish independently checked
  incumbents before deadlines. Cold startup, resident loading, IPC, verification,
  replacements and overruns are reported separately. This is not a real-time
  guarantee or permission to restart an allowance after a native overrun.

The [24-run objective/feature ablation](../reports/controller_ablations.json),
[geometry pilot](../reports/controller_geometry.json),
[recipe pilot](../reports/controller_recipes.json),
[B2 comparison](../reports/controller_pilot.json) and
[isolated deadline diagnostic](../reports/controller_deadlines.json) preserve
negative findings. All three initial models fail the uniform-predictor validation
CE gate. After expert iteration, only seed 2 narrowly beats uniform CE
(1.7554 versus 1.7580); the other two fail. This does not meet the promotion gate.
The final initial-model and
[expert-retrained comparison](../reports/controller_expert.json) each yield
**0 wins / 108 ties / 0 losses** against native B2 on the 12 held inputs,
three seeds and 0.1/1/10-second requested allowances. Both family-clustered
intervals are `[0, 0]`. Initial-model scoring consumes a median 1.54% of search
time (maximum 3.30%); 96/108 learned runs consult the model. The isolated
one-seed diagnostic yields **0 / 9 / 0**, with a descriptive p99 wall overrun
of 4.4 ms including cold and resident observations. Ordinary native calls can
still overrun (up to 93 ms in the initial-model pilot), so their final outputs
are not substituted for strict deadline observations.
Do not scale or activate hyperbolic geometry/full equality saturation on the
strength of these results. The immediate research gate remains a reproducible
held-family ranking gain followed by a positive equal-time search interval.

Verification: **440 module tests ON; 395 passing / 45 optional skips OFF**;
native Catch2, ASan/UBSan and TSan each pass **172 assertions / eight cases**.
Builds use isolated parent snapshot `a7af355`, preserving concurrent parent edits.
Historical parent ON/OFF logs reported **612 passing, one skipped and three
failures**, but later import-path assertions exposed an editable-install
interception; those logs are superseded as isolated build evidence by the clean
checks above. Parent search convergence remains open. A garden auditor's overly strict
assumption about reused stronger-domain queries was corrected; affected edges
were replayed before clearing quarantine, with the local resolution journal
retained. This was a metadata/auditor defect, not an admitted equality failure.

Reproduce with `MLX_ENABLE_TF32=0`, one FLINT thread per worker and an explicitly
selected compatible native build. Commands are in
[`scripts/controller_campaign.py`](../scripts/controller_campaign.py)
(`prepare`, `train`, `student`, `compare`, `recipes`),
[`controller_deadline_report.py`](../scripts/controller_deadline_report.py), and
[`controller_receipt.py`](../scripts/controller_receipt.py).
Current local views are `local/controller-features-v5` and
`local/controller-expert-v7`; models are `local/controller-final-v6/full` and
`local/controller-expert-models-v7`, each under `seed-{0,1,2}/best`. Completed
views cannot be overwritten; changed configurations need new output directories.
Source snapshots and hashes distinguish historical prototypes from final runs.
Frozen test expression shards, copied book inputs and extracted notebooks were
not opened for training; raw source admission flags are unchanged.

### Findings that motivate the change

The [reproducible diagnostic](../scripts/concept_diagnostics.py) and
[receipt](../reports/concept_diagnostics.json) expose two representation limits:

1. **Coefficient values are lost.** `4*x^2+12*x*y+9*y^2` and
   `5*x^2+12*x*y+9*y^2` produce identical network inputs, including adjacency
   and action features. The first factors to `(2*x+3*y)^2`, reducing LeafCount
   from 15 to nine; factoring the second leaves 15. All three trained models
   and an untrained model give identical policy/value outputs. Positive integer
   coefficients currently carry sign and bit lengths, not their exact values.
   More examples cannot resolve identical inputs with different desired decisions.
2. **Variable incidence is insufficiently represented.** The nine-term expanded
   product `(a+b+c)*(d+e+f)` and the quadratic formed by two triangles plus three
   matching edges both have six variables of degree three. Factoring reduces the
   first from 28 leaves to nine and leaves the second at 28. The DAGs differ,
   but bottom-up anonymous aggregation and structure-free global attention give
   effectively identical root predictions (policy differences below `1e-6`).
   A plain anonymous message-passing network can still fail on regular graphs;
   merely adding parent edges or attention heads is not a sufficient remedy.

These probes are diagnostic fixtures, not newly admitted training or evaluation
corpora. Both contain distinct functions, with independent separating witnesses;
their contrast is not an equality edge. Each actual factor transformation is
checked exactly and independently.

Other measured constraints support a smaller, better-informed design:

- **231/824 training decisions** have target-entropy gap from uniform below
  0.01 nat; only **22/824** train decisions begin an uphill expert move. Near-ties
  are useful controls but weak policy-ranking supervision.
- Counterfactuals usually stop after one action, whereas expert actions receive
  their recorded continuation. Their best-known costs are valid feasible bounds,
  but unequal search effort can bias preferences toward the demonstrated path.
- The training features encode a fixed two-second / 2,048-action budget, while
  the current teacher uses ten seconds / 20,000 actions and evaluation requests
  0.1 or one second. These constant training features do not establish learned
  budget conditioning.
- Stage A expresses an `8*512*512*64` float32 max-pool intermediate: **512 MiB per
  depth level if materialized**. This is a tensor-shape estimate, not a measured
  allocation; fusion may avoid materializing it. Recorded training peaks reached
  **16.6 GiB** for about 1.8 MiB of weights. The model repeatedly computes dense
  whole-DAG aggregates at every depth; this is an algorithmic cost, not evidence
  that the mathematical task requires a large network.
- The [latest comparison](../reports/search_seed_neural_pilot.json) has no positive
  interval over B2. A call returned 5.75 seconds beyond its allowance. Better
  predictions alone cannot make that a strict wall-time comparison.

### Proposed architecture: arithmetic features plus relational local control

First build a small linear or 32–64-unit MLP action scorer from cheap structural
features, then a sparse relational model only if it adds value. Target fewer than
50k parameters for the small scorer; this is an experimental size target, not a
claim that it is sufficient. Use the same native session for guided search and
B2. Do not add a third search implementation or a Python callback per candidate.

**Numbers:** retain exact numerator/denominator values in source records. Test
bounded signed digit/limb encodings, lengths, and cheap residues/divisibility
features. Mark unsupported large encodings explicitly rather than silently
truncating an expression. Fixed modular fingerprints are not collision-free and
are never equality evidence. A neural prediction does not perform arithmetic
on behalf of the kernel.

**Relations:** preserve operator/argument roles, shared variable identity and
term–variable incidence without symbol-name embeddings. Add subset-to-complement
overlap, syntactic denominator sharing and coefficient-content features. Start
with cheap co-occurrence statistics; for the six-variable probe, triangle counts
are zero versus two. Then ablate a small variable-pair channel that composes
relations through a third variable, rather than just pooling pair tokens. With
at most eight variables, a `V*V` channel is small even when the expression is
large. It is not a complete graph invariant or a factorization oracle. This
direction is motivated by [higher-order graph networks](https://proceedings.neurips.cc/paper/2019/hash/bb04af0f7ecaee4aae62035497da1387-Abstract.html),
not a claim that their general expressiveness theorem automatically applies to
our arithmetic model.

**Efficiency:** use sparse edge reductions and compute only the nodes at the
current topological level. Cache goal-independent local subtree embeddings by
owning expression/context, encoder version and checkpoint identity; include
domain identity when features depend on it. Recompute every affected ancestor
when replacement changes all equal occurrences. Keep root/global summaries
separate from cached subtree vectors. Score candidates in batches using local
context and the small relation channel, without dense attention over every node.
All online features must be cheaper than the operations they schedule: no hidden
factorization, canonical rational normalization or expensive polynomial conversion.

**Decision:** learn an improvement relative to the fixed B2 ordering and a
separate censored operation-cost estimate. Let a controller use actual remaining
time to decide when to consult the model and which action to try. It may abstain
on no-choice, near-tie or unsupported states. Keep structural benefit and resource
conditioning separate until multi-budget labels exist. This is a hypothesis to
test, not an optimal scheduling formula or a guarantee to beat full-budget B2.

Hyperbolic embeddings are a lower-priority controlled experiment.
[Poincaré embeddings](https://proceedings.neurips.cc/paper/2017/hash/59dfa2df42d9e3d41f5b02bfc32229dd-Abstract.html)
are designed for latent hierarchies; our immediate failures concern missing
coefficient information and variable relations in a shared DAG. A change of
metric cannot recover discarded input values. Test curvature only after those
features work, holding data, parameter budget and training effort fixed.

### A second conceptual bet: choose short algebra strategies

Test whether the task can be reduced to selecting a short checked recipe before
scoring thousands of primitive moves. Start with eight to twelve fixed recipes,
such as cancellation, common-denominator then factored parts, selected-term merge
then numerator factoring, collection in a chosen variable, or bounded partial
fractions. Mine additional two-to-four-step sketches from TRAIN trajectories
only. Instantiate arguments from registered typed operations; execute and check
every primitive step. No generated executable rules are introduced.

The network chooses a region and recipe; native code handles its bounded local
execution. This is an algorithm-portfolio hypothesis, analogous to
[SATzilla](https://arxiv.org/abs/1111.2249), rather than an assertion that a small
recipe set covers rational simplification. First measure an explicitly offline
oracle's headroom: if even the best recipe on each case cannot improve B2, do not
train a selector for that portfolio. An oracle that tried all recipes is not a
deployable speed result.

Compare native B2, a deterministic recipe controller, and a learned controller
with the identical recipes. Credit a recipe improvement to the action library
unless learning improves the matched deterministic controller. Charge primitive
algebra calls, elapsed time and action depth for every internal step; a long
recipe must not receive a one-action allowance. Preserve temporary growth and
expand recipes back into ordinary replay traces. This is a separate action-space
experiment from the fixed-catalogue neural-versus-B2 ablation.

### Training and inexpensive automatic data

Keep the existing soft-CE objective as a control. Test pairwise preferences and
advantage targets on informative competing actions, with equal continuation
budgets for sampled siblings. Preserve normalized terminal cost and action
penalty as the NS-2 control; separately test predicting terminal LeafCount benefit
without charging every action the same artificial work cost, with real execution
cost handled by the scheduler. Record exploration coverage and feasible endpoints;
an unsearched sibling is unknown, not mathematically worse. Uniform targets can
be downweighted for policy learning while retaining their cost observations.

A separate low-cost pretraining experiment can use the checked graph before
asking which path is best. Learn **two representations**: one semantic head
encouraged to agree across checked equivalent forms, and one form head retaining
syntax, LeafCount and action context. The policy must see the form head; collapsing
equivalent expressions into one policy vector would discard the very differences
search needs. Train the semantic head contrastively on train-only, condition-
compatible equality edges, with nearby coefficient/structure perturbations as
negatives only when an exact independent witness separates them. This requires
no shortest-path labels. Compare supervised-only training with the added auxiliary
loss at equal compute; a lower contrastive loss is not a search improvement.
Neither learned head determines expression identity or certifies equality.

| Data source | Small first experiment | What it teaches |
|---|---|---|
| Existing stored states/attempts | Re-encode and relabel the current train partition; replay once into the existing content-addressed store where only digests were saved | Fix the representation/loss without purchasing more algebra calls |
| Original contrast constructors | 200 small train-only seeds: factorable/non-factorable same-bit coefficients, different variable-sharing patterns, distractor term subsets and numerator/denominator competitions | Distinguish decisions current features collapse; contrast inputs need not be equivalent |
| Bounded transformation graphs | 64 states per small seed, with matched sibling budgets and graph-derived labels; bounded B4 on an explicitly small catalogue when affordable | Both shrinking and growing moves, equal treatment of competing continuations, transposition reuse |
| Student-visited train states | Approximately 30% of the next teacher-compute budget, retaining the base mixture and unresolved cases | Repair actual policy failures and state-distribution shift |
| Verified reverse constructions | A separately tagged inverse-scramble control on the same eligible seeds | Cheap known paths and a check on generator shortcuts, not the main evidence of generalization |

Generate these mechanisms ourselves; do not copy book/notebook expressions or
use validation failures to manufacture training seeds. Keep all contexts,
subexpressions, variants and descendants in the same ancestry partition. Do not
count a coefficient change or a correlated graph state as an independent family.
Review throughput and decision quality on the 200-seed pilot before scaling;
no examples-per-second claim is assumed. Preserve coefficient-size and expression-
size holdouts as well as construction ancestry. References and global optima
are not required: checked feasible continuations are useful supervision.
Use the existing garden store and derived dataset views. Store constructor
parameters and new checked blobs once, rather than creating another parallel
corpus builder or duplicating old collections. Historical exports stay immutable.

This combines local region/action selection, as explored in
[NeuRewriter](https://proceedings.neurips.cc/paper/2019/hash/131f383b434fdf48079bff1e44e2d9a5-Abstract.html),
with planning-generated supervision and iterative student-state collection,
as in [Expert Iteration](https://arxiv.org/abs/1705.08439) and
[DAgger](https://proceedings.mlr.press/v15/ross11a.html). Their results do not
establish effectiveness on WolfSymb. Use their ideas, not an unreviewed external
dataset or implementation. Backward problem construction is also a useful idea
from [symbolic-mathematics generation](https://arxiv.org/abs/1912.01412); retain
primitive and designated-variable provenance for later antiderivative work,
while current training remains rational simplification.

An equality-saturation branch is optional after the cheaper controls. Test
bounded local ring-identity pockets, with exact checks and condition-bearing
classes, against the existing transposition graph. [egg](https://arxiv.org/abs/2004.03082)
shows how to retain alternative equivalent forms, but does not make factoring
free or remove our domain checks. Do not union `x/x` with one without its recorded
nonzero condition. Full saturation or replacing the search engine is not the
first implementation step.

### Experiment order and decisions

| Target | Experiment | Required evidence / pivot |
|---|---|---|
| 24 October | Reproduce information-loss and label diagnostics | Done in the receipt above; keep these fixtures as future representation tests |
| 26 October | Coefficient/relational features; linear/MLP control; deadline harness | Distinguish the probes, preserve renaming/candidate correspondence and commutative symmetry; measure full feature cost |
| 27–28 October | Native cheap scorer, recipe-oracle headroom and sparse/pair-channel ablations | Same data and labels across architecture comparisons; matched deterministic recipes as a control; target total feature/inference overhead below 5% per request, with p95 single-decision scoring below 1 ms as a measured target |
| 29–30 October | Matched sibling continuation labels and the 200-seed automatic pilot | Hold features/model fixed for loss comparisons; more useful margins and uphill decisions per CPU hour, with all checks and censoring retained |
| 2–6 November | Freeze the candidate configuration and run broader validation | Seeds 0/1/2, 0.1/1/10-second profiles, native B2, identical action catalogues, full wall accounting and paired ancestry-clustered intervals; frozen test remains closed |

Vary representation, architecture and objective in separate comparisons. Re-run
the old model control on the same partitions rather than attributing every change
to network geometry. Keep parameter counts, sample/update counts, compute time,
memory and teacher effort in the report. A factorability-probe success is not a
search-quality gain. Existing three-component validation is adequate for a pilot,
not broad generalization; reserve additional independent mechanisms before a
headline experiment and train fresh controls for any new split.

Run wall control in parallel with model work. A predictor cannot impose a hard
deadline on a non-interruptible FLINT call. Prototype a warm, isolated worker
that owns its kernel and emits fully checked incumbent snapshots. A supervisor
can return the latest admitted snapshot and replace an overrun worker. Include
IPC, queuing, serialization and verification in request timing; report cold
startup/model loading separately, and include them in cold-start request totals.
Keep resident-model runs a separate regime. Measure p99 return overrun, worker recovery and
lost-work cost; process isolation is not a real-time OS guarantee. Never kill a
thread inside shared kernel state or restart the allowance after a slow call.

Keep the runtime optional and default B0/B1/B2 unchanged. A new encoder/model
needs a distinct checkpoint contract, NumPy/native parity and bounded owning
caches. Reuse native search now; migrate through the parent strategy hook when
its action/domain/budget contract supports the same behavior. No Python or ML
framework dependency enters the kernel. Keep the existing eight-worker,
one-FLINT-thread, 24-GiB MLX and one-hour resumable-job limits.

If corrected features plus the cheap native controller cannot improve native B2
under reliable budgets, inspect missing actions and teacher quality before a
larger neural model or a larger corpus. If higher-order features add no measured
benefit over the cheap scorer, remove them. Retain NS-2's promotion thresholds;
failed earlier gates do not become passes through architectural novelty.

## Week 1: 23–30 October — search and useful trajectories

Commit the existing module before changes. Archive historical N-1 / NN-EXEC-1
and superseded local collections, preserving frozen reservations and paths
needed by historical reports. Coverage-v2-r2 is the active benchmark.

Check transformations exactly at the changed subtree before caching successful
results. Congruence then establishes equality of rebuilt expressions; full
endpoint verification and independent checks remain separate. Reuse immutable,
owning proposal metadata. Fix stale frontier work and replay's six-step cap.
Preserve existing default B0/B1/B2 calls; explicitly select catalogue v2 here.
A global catalogue-default change is a separate compatibility decision.

Re-measure native B2 at 0.1, 1 and 10 seconds on fixed development inputs.
Report states, actions, reached/expanded depth, selected trace depth, cost,
checker/algebra/orchestration time, full wall time and overruns. Compare old
and new runtimes against the same parent snapshot. Run ON/OFF, replay,
ownership, native-only and sanitizer checks.

Rebuild an engineering garden with owned 100–999-leaf seeds, best-first
interleaving, 64 states per seed, depth 12, 2,048 graph actions and separate
512-action B2/B3/B4 teachers. The initial reduced catalogue uses two selected
targets and eight subset proposals. Record truncation; do not claim complete
enumeration. Keep one FLINT thread per worker, at most eight workers and
one-hour resumable jobs. The 50-family pilot is a throughput and label test,
not Phase C's 5,000-family gate.

## Week 2: 30 October–6 November — multi-step ns-s and comparison

Replay the new graph and teacher paths. Train the existing 462,517-parameter
ns-s model on graph continuation targets with seeds 0/1/2, float32, AdamW,
validation early stopping and safe checkpoint resume. NumPy remains the
inference specification. First use bounded 256-node / 128-action features;
report excluded shapes rather than truncating mathematical inputs.

Use identical configured actions for learned search and B2, counting feature
construction, loading, inference, algebra and verification inside the shared
wall allowance. Report resident and cold loading separately. Clear solver
caches between problems. Include 0.1, 1 and 10 second budgets, three size
strata where supported, checked anytime outputs and complete path replay.
Use validation for development; do not open frozen test shards.

The first engineering model already trained on one-step data and tied B2.
The next comparison must expose whether multi-step targets improve decisions,
whether overhead consumes that benefit, and where feature bounds cause
fallback. Do not scale a model merely because training loss falls.

## Weeks 3–4: 6–20 November — efficiency, controls and decision

Reduce repeated feature/embedding work. Add value/cost-guided frontier control
only with parity and equal-action-budget diagnostics. Compare native search
separately from Python learned search to expose orchestration costs. Native
inference stays optional and follows NumPy/C++ parity before use.

Generate checked gardens from student failures on train partitions only.
Add the inverse-scramble control on the same eligible seeds with verified
reverse paths. Reserve whole construction/equivalence families across splits;
do not count correlated states as independent evaluation samples. Finish
factory review and cross-registry reservations before headline claims.

Freeze architecture, data, budgets and validation-selected checkpoints before
the test run. Report both frozen ablations, three seeds and paired confidence
intervals clustered by template and seed family. Retain negative results.
Apply NS-2's thresholds and pivot rule. Production integration additionally
requires the no-model parent regression gate. This is a dated work plan, not
a scheduled background job.

## Automatic learning from expression and modification graphs

Each admitted edge supplies a source, typed action, target, LeafCount change,
observed operation time and output size. These are generated without a human
writing a preferred rewrite. Exact local checks, independent endpoint checks
and the deterministic 5% modular sample retain their separate statuses.
Modular agreement is a bug detector, not a certificate.

Immediate LeafCount change is useful auxiliary data. Policy supervision uses
the best verified continuation: normalized terminal cost plus 0.01 per action,
including the selected action, with temperature 0.05. An increase can therefore
be preferred if it leads to a sufficiently better endpoint. The cost head
separately uses measured time/output size, with timeout censoring. Unexecuted
actions and continuations without a feasible endpoint remain masked. Cycles
do not create improvement or independent evidence.

This is automatic search-generated supervision and subsequent expert
iteration. It still depends on a designed action catalogue, objective, checker
and validation protocol. It does not establish an unassisted-learning claim,
optimality outside the explored graph, or neural benefit by itself.

## Reproduction entry points

Use a compatible isolated native build on `PYTHONPATH`; preserve the pinned
research venv's installed kernel. Snapshot sources before long jobs.

```sh
python wolf_neural_module/scripts/rebuild_garden.py OUTPUT \
  --reservations wolf_neural_module/local/benchmark-candidate-v3/manifest.json \
    wolf_neural_module/local/benchmark-coverage-v2-r2/manifest.json \
  --families 50 --workers 8 --seconds 3500
python -m wolfsymb_neural.learning.graph_teacher GARDEN DATASET \
  --train 128 --validation 32 --seconds 3500
MLX_ENABLE_TF32=0 python -m wolfsymb_neural.learning.training train \
  DATASET CHECKPOINT --seed 0 --batch-size 8 --seconds 3500
```

Keep completed data/checkpoints local, with source/version hashes in reports.
Checkpoint at least every five minutes and at each bounded job's end. Never
silently resume after source, configuration, kernel or data identity changes.
