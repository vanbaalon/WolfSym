# Neural simplifier status — 24 October 2026

The module is committed at `e56131e`. The optional native runtime and first
three small models exist. **No model has been promoted or demonstrated stronger
simplification than B2.** NS-2 v2.1 remains the governing specification.

| Work | Evidence | Next gate |
|---|---|---|
| Version control / archives | Commits `e56131e`, `15f79d6`, `42baa43`; 22 local directories and historical plans archived | New work remains versioned |
| Deterministic search | [0.1.6 depth diagnostic](search_depth_checkpoint.json): local proofs, proposal reuse; prior throughput restored; depths through nine on cancellation case | Largest propagator case remains shallow; no quality gain on this diagnostic |
| Depth repair / regressions | 343 module tests ON; 319 / 24 skips OFF; 573 parent tests each; 79 CTest cases; ASan/UBSan and TSan 159 assertions each | Updated wheel packaging and moving-parent integration remain open |
| Benchmark | Coverage-v2-r2: 1,500 train / 500 validation / 500 frozen test inputs | Equal-time cold Mathematica observations; test remains untouched |
| Larger garden | [Receipt](larger_garden_checkpoint.json): **50 families, 2,960 states, 71,315 replayed edges**, 40 train / 10 validation; **150 replayed teacher traces**, up to depth 12 | Factory/scale review and inverse-scramble control |
| Multi-step network | Same 462,517 parameters; 128 train / 32 validation decisions; seeds 0/1/2; safe resume passes | 94/96 golden rankings match despite numeric parity; resolve near-tie stability |
| Equal-time pilot | [Report](graph_neural_pilot.json): **2 wins / 68 ties / 2 losses** versus Python B2; 0.1/1/10 s; about 18% median inference share | Family-clustered interval crosses zero; no benefit/promotion claim |
| Data boundaries | Authored collections unassigned; public/private expressions evaluation-only; older test ancestry reserved | Cross-registry admission audit before headline claims |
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
models are local at `local/neural-graph-ns-s-v1/seed-{0,1,2}/best`.

Historical receipts are indexed in the
[archived detailed status](archive/STATUS_2026-10-23_baseline.md).
