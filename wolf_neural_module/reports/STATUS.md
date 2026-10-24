# Neural simplifier status — 24 October 2026

The module baseline is committed at `e56131e`. The optional native runtime,
graph models and authored-trajectory fine-tunes exist. **No model has passed
the gate for stronger simplification than B2 or been promoted.** NS-2 v2.1
remains the governing specification.

| Work | Evidence | Next gate |
|---|---|---|
| Version control / archives | Commits `e56131e`, `15f79d6`, `42baa43`; 22 local directories and historical plans archived | New work remains versioned |
| Deterministic search | [0.1.6 depth diagnostic](search_depth_checkpoint.json): local proofs, proposal reuse; prior throughput restored; depths through nine on cancellation case | Largest propagator case remains shallow; no quality gain on this diagnostic |
| Regressions | Current Python/module changes: **392 tests ON; 366 / 26 skips OFF**, including 31 new book-reader/ingestion checks; concurrent `test_search_seeds.py` work excluded. Prior native campaign: 573 parent tests each; 79 CTest; ASan/UBSan and TSan 159 assertions each | Fixed parent snapshot; moving-parent integration remains open; C++ runtime unchanged in this increment |
| Benchmark | Coverage-v2-r2: 1,500 train / 500 validation / 500 frozen test inputs | Equal-time cold Mathematica observations; test remains untouched |
| Larger garden | [Receipt](larger_garden_checkpoint.json): **50 families, 2,960 states, 71,315 replayed edges**, 40 train / 10 validation; **150 replayed teacher traces**, up to depth 12 | Factory/scale review and inverse-scramble control |
| Earlier graph network | 462,517 parameters; 128 train / 32 validation decisions; seeds 0/1/2 | [Earlier pilot](graph_neural_pilot.json): 2 wins / 68 ties / 2 losses versus Python B2; 94/96 golden rankings match |
| Authored multi-step training | [Admission](multistep_training_admission.json): **436 train / 64 validation records**, 2,672 / 315 decisions; 2,496 expert steps and 9,948 counterfactuals checked; nine oversized states excluded | Engineering-only split: five held families, two motif components; 56 incomplete renaming audits and 186 truncated difficulty catalogues |
| Latest network pilot | [Report](multistep_neural_pilot.json): three fine-tunes; **753/753 golden rankings**; action-only search gives **4 wins / 41 ties / 0 losses** versus prior networks, **1 / 43 / 1** versus Python B2; about **14%** median inference share | No positive interval over B2. Native B2/B3: 0 wins / 36 ties / 9 losses each. Seed 2 regresses on prior graph validation loss |
| Learned frontier | Value-guided pilot: 0 wins / 36 ties / 9 losses versus Python B2; about 30% inference share | Explicit opt-in; action ranking remains the training default; cost/stop control and native learned inference remain pending |
| Data boundaries | Original authored exports stay unassigned; this derived multi-step split is user-authorized engineering training. Extracted public/private expressions remain evaluation-only | Cross-registry admission audit before headline claims; frozen tests untouched |
| Next data sources | [CA-1.3 acquisition strategy](../docs/CORPUS_ACQUISITION_PLAN.md): next 500 candidates target 350 original computation intermediates, 100 new authored mechanisms and 50 inverse controls; external workloads and book exercises have separate tracks | Inspect factory samples and artifact eligibility first; training targets are not completed or admitted data |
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

Historical receipts are indexed in the
[archived detailed status](archive/STATUS_2026-10-23_baseline.md).
