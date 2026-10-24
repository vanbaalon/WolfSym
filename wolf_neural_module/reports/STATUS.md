# Neural simplifier status — 24 October 2026

The module baseline is committed at `e56131e`. The optional native runtime,
graph models and authored-trajectory fine-tunes exist. **No model has passed
the gate for stronger simplification than B2 or been promoted.** NS-2 v2.1
remains the governing specification.

The [next-round plan](../docs/SIMPLIFIER_TRAINING_SPRINT.md#next-round-learn-useful-decisions-and-control-exploration)
is recorded as **planned, not implemented**: R0 diagnostics → R1 informative
fitting → R2 lazy scheduling and R3 reversible/horizon data → R4 training → R5
controlled evaluation. It fixes matched controls, stop/go criteria and a
6 November decision target; frozen tests stay closed and NS-2 gates are unchanged.

The [stronger-teacher round](strong_teacher_checkpoint.json) is complete:
24 larger TRAIN seeds, 72 checked search observations, and 48 new checked prefix
queries give **282 train / 12 unchanged validation frames**. Offline path replay
finds headroom on 9/24 inputs at 0.1 seconds and 6/24 at one second. Three new
controllers still fail uniform validation CE and give **0 wins / 108 ties / 0
losses** versus native B2. No promotion. All 27 affected garden families were
replayed, with zero quarantines/unchecked edges. Current module checks:
**458 ON; 403 / 55 optional skips OFF**. See the
[campaign update](../docs/SIMPLIFIER_TRAINING_SPRINT.md#priority-follow-through--24-october)
for the source checkpoints, limits and next independent reversible-family work.

The conceptual revision is implemented: arithmetic-aware features, a cheap native
B2 controller, matched sibling teachers, semantic/pairwise supervision, checked
recipe portfolios, sparse relational controls and a completed training-only
expert-iteration round. See the [implementation receipt](controller_implementation.json)
and [current campaign checkpoint](../docs/SIMPLIFIER_TRAINING_SPRINT.md#implementation-checkpoint--24-october).
There is still **no demonstrated neural advantage or promotion**. Initial models
all fail uniform validation CE; only one of three retrained seeds narrowly passes
that individual metric. Later scaling gates remain open.

[Priority follow-through](search_priority_checkpoint.json): conditional oracle
headroom, an instrumented broader validation, train-mined subtree strategies and
matched old-model controls are complete as pilots. Broader validation still gives
**0 wins / 54 ties / 0 losses**. Old ns-s chooses better known actions than the
cheap controller on the matched cohort, despite worse probability calibration;
that has not become a search gain. Inverse-control machinery found **21 train /
zero validation** seeds with compatible reverse constructions, so its comparison
remains gated. [Executable parent probes](search_integration_contract.json)
document five integration contract gaps.

| Current revision | Evidence | Gate |
|---|---|---|
| Native learned controller | Runtime 0.2.3 / arithmetic-relations/4; 13,827 parameters; shared native B2 loop; bounded immutable caches, explicit model selection | [Initial pilot](controller_pilot.json) and [expert retrains](controller_expert.json): each 0 wins / 108 ties / 0 losses versus B2; positive held-family interval required |
| Matched data and self-learning | 234 train / 12 validation frames, then 49 train-only student failures; one shared expression store; 57,234 edges replayed, zero quarantines/unchecked | [Receipt and garden audit](controller_implementation.json); three held components are engineering evidence, not Phase C scale |
| Training and geometry | 24 objective/feature ablation runs, six geometry controls, three expert retrains; 216/216 actual-panel NumPy/MLX/C++ golden rankings | [Ablations](controller_ablations.json), [geometry](controller_geometry.json); broad validation improvement still required |
| Recipes and strict budgets | Twelve replayable recipes; oracle headroom 2/16 training cases; matched deterministic selector control; isolated checked incumbents | [Recipes](controller_recipes.json), [deadline observations](controller_deadlines.json); no speed/generalization claim |
| Current verification | 453 module tests ON; 402 / 51 optional skips OFF; native 172 assertions / eight cases; prior module sanitizer evidence retained | Asserted staged binaries at parent `04c1f1d`: 726 passing / one skip ON and OFF. Older parent tests were intercepted by an editable finder and are superseded as isolated-build evidence; strategy contract integration remains open |

The table below retains earlier campaign evidence and its then-open gates; the
revision above supersedes pending implementation statements about native learned
inference, arithmetic features, semantic training and student-failure mining.

| Work | Evidence | Next gate |
|---|---|---|
| Version control / archives | Commits `e56131e`, `15f79d6`, `42baa43`; 22 local directories and historical plans archived | New work remains versioned |
| Deterministic search | [0.1.6 depth diagnostic](search_depth_checkpoint.json): local proofs, proposal reuse; prior throughput restored; depths through nine on cancellation case | Largest propagator case remains shallow; no quality gain on this diagnostic |
| Regressions | Current Python/module changes: **411 tests ON; 383 / 28 skips OFF**, including all 11 new seed tests and eight training-adapter checks. Prior native campaign: 573 parent tests each; 79 CTest; ASan/UBSan and TSan 159 assertions each | Fixed parent snapshot; moving-parent integration remains open; C++ runtime unchanged in this increment |
| Benchmark | Coverage-v2-r2: 1,500 train / 500 validation / 500 frozen test inputs | Equal-time cold Mathematica observations; test remains untouched |
| Larger garden | [Receipt](larger_garden_checkpoint.json): **50 families, 2,960 states, 71,315 replayed edges**, 40 train / 10 validation; **150 replayed teacher traces**, up to depth 12 | Factory/scale review and inverse-scramble control |
| Earlier graph network | 462,517 parameters; 128 train / 32 validation decisions; seeds 0/1/2 | [Earlier pilot](graph_neural_pilot.json): 2 wins / 68 ties / 2 losses versus Python B2; 94/96 golden rankings match |
| Authored multi-step training | [Admission](multistep_training_admission.json): **436 train / 64 validation records**, 2,672 / 315 decisions; 2,496 expert steps and 9,948 counterfactuals checked; nine oversized states excluded | Engineering-only split: five held families, two motif components; 56 incomplete renaming audits and 186 truncated difficulty catalogues |
| Authored network pilot | [Report](multistep_neural_pilot.json): three fine-tunes; **753/753 golden rankings**; action-only search gives **4 wins / 41 ties / 0 losses** versus prior networks, **1 / 43 / 1** versus Python B2; about **14%** median inference share | No positive interval over B2. Native B2/B3: 0 wins / 36 ties / 9 losses each. Seed 2 regresses on prior graph validation loss |
| Original computation seeds | [Source report](search_seeds_500_v1.json): **500 inputs, 51 families**, 150 / 200 / 150 by size; all regenerate; raw export stays unassigned | Human review, 17 unsupported five-symbol renaming audits, inverse-scramble controls and full cross-registry admission remain open |
| Automatic training supervision | [Derived admission](search_seed_training_admission.json): native **0.1.6** teachers on 372 eligible seeds; **350 checked paths / 1,298 steps**, depth up to 16. **824 train / 460 validation decisions**, 5,134 counterfactuals, 305 modular edge samples | 128 protected-lineage seeds excluded; 22 unresolved seeds are not stop labels. Sixteen states excluded by feature bounds. Three validation ancestry components; complete 64-state gardens and Phase C gates remain open |
| Computation-seed network pilot | [Report](search_seed_neural_pilot.json): three fresh ns-s models; **1,380/1,380 golden rankings**, seven outcome-unfiltered held inputs with requested 0.1 / 1 second allowances. **14 wins / 25 ties / 3 losses** versus Python B2; **5 / 26 / 11** versus native B2 | Intervals include zero; no promotion. Algebra calls overran by up to **5.75 s**, so these are descriptive final-output results, not a strict wall-time ablation. Next data mining is training-only student failures; validation cases cannot become training seeds |
| Representation / conceptual revision | [Reproduced probes](concept_diagnostics.json): coefficient changes can produce **identical network inputs** despite different factoring outcomes; a regular variable-incidence example is also indistinguishable up to roundoff. 231/824 train targets are near-uniform; only 22 begin uphill moves | [Revised campaign](../docs/SIMPLIFIER_TRAINING_SPRINT.md#24-october-revision-informative-representations-and-a-cheap-learned-scheduler): arithmetic/relational features, cheap native control, short recipe portfolios, matched counterfactual training and deadline isolation before scaling the unchanged model |
| Learned frontier | Value-guided pilot: 0 wins / 36 ties / 9 losses versus Python B2; about 30% inference share | Explicit opt-in; action ranking remains the training default; cost/stop control and native learned inference remain pending |
| Data boundaries | Original authored exports stay unassigned; this derived multi-step split is user-authorized engineering training. Extracted public/private expressions remain evaluation-only | Cross-registry admission audit before headline claims; frozen tests untouched |
| Next data sources | [CA-1.3 acquisition strategy](../docs/CORPUS_ACQUISITION_PLAN.md): the 500-computation batch now supplies engineering supervision; the separate 350/100/50 curriculum mixture and inverse controls remain incomplete | Prioritize checked student failures and missing mechanisms over more small book controls; external inputs remain separate |
| Book/exercise practice | [Pilot receipt](textbook_practice_pilot.json): **43 checked static inputs**, ORCCA 36 / Active Calculus 7; 37 worked-example statements, three exercises, three activity tasks. All selected paths replay and pass eight guarded independent endpoint evaluations | All below 100 leaves and zero/one-step paths: small external controls, not multi-step training. Cross-registry/rights admission pending; copied book inputs excluded from training |
| Search convergence | Parent strategy hook exists; learned search still uses the module's reference B2 | [Adapter contract](../docs/UPSTREAM_REQUESTS.md#search-convergence-contract): target multiplicity, typed actions, domains and budgets |
| Native inference / promotion | Optional runtime, no ML framework linked into kernel | Accelerate parity, frozen ablations, family-clustered intervals, no-model regressions |

The active benchmark is `local/benchmark-coverage-v2-r2`. Earlier frozen
registries remain reservation evidence. Active old data, the research venv,
historical garden index and current model files retain their paths. See
[archive receipt](archive_2026-10-23.json) for hashes and relocated paths.
Frozen generators remain versioned to reproduce historical corpora; new jobs
use fresh directories and record their own source/kernel identities.

The [2–4 week execution plan](../docs/SIMPLIFIER_TRAINING_SPRINT.md) targets a
broader validation result by **6 November**, with extended ablations
and a go/no-go decision by **20 November**. Antiderivatives remain deferred;
the designated-variable interface is retained for that later work.

[Verification receipt](neural_campaign_checkpoint.json): builds/regressions use
the fixed `e56131e` parent snapshot, excluding concurrent kernel edits. The new
graph models are local at `local/neural-graph-ns-s-v1/seed-{0,1,2}/best`.
The new action-only fine-tunes are at
`local/neural-multistep-ns-s-v1/seed-{0,1,2}/action-only`; the original experimental
value-guided checkpoints remain in `best`. All are explicitly selected research
models. Completed datasets and training jobs retain their pinned source snapshots.

The computation-seed dataset is `local/search-seed-teacher-current-v2`, with
models at `local/neural-search-seeds-current-v2/seed-{0,1,2}/best`. These are
fresh small-network trials, not an old-data versus augmented-data ablation.
Earlier legacy-teacher and one-validation-component smoke runs retain separate
local directories and source snapshots; they are not promoted or pooled into
the new comparison. The next promotion work remains data-only controlled
comparisons, inference/orchestration efficiency and broader independent validation.

Historical receipts are indexed in the
[archived detailed status](archive/STATUS_2026-10-23_baseline.md).
