# Neural simplifier status — 23 October 2026

The module is committed at `e56131e`. The optional native runtime and first
three small models exist. **No model has been promoted or demonstrated stronger
simplification than B2.** NS-2 v2.1 remains the governing specification.

| Work | Evidence | Next gate |
|---|---|---|
| Version control / archives | Module tracked; 22 superseded local directories relocated with compatibility links; N-1 / NN-EXEC-1 archived | Record verification against a fixed parent snapshot |
| Deterministic search | B0–B4, typed v2.1 actions, exact checking and replay | Measure local-proof/proposal-cache increment at 0.1, 1 and 10 seconds |
| Depth repair | Recorded replay depths through 256; stale frontier entries skipped; depth statistics added | ON/OFF/native regressions and sanitizer receipt |
| Benchmark | Coverage-v2-r2: 1,500 train / 500 validation / 500 frozen test inputs | Equal-time cold Mathematica observations; test remains untouched |
| Larger garden | `local/garden-larger-v2`: **50 families, 2,960 states, 71,315 edges**, 40 train / 10 validation; **150 replayed B2/B3/B4 traces** | Full graph replay, multi-step supervision, factory/scale gates |
| Network | ns-s, 462,517 parameters; safe MLX resume; NumPy reference; seeds 0/1/2 | Multi-step training; reduce overhead; equal total wall-time comparison |
| First pilot | [Pilot report](neural_pilot.json): 16 cold / 16 resident pairs all tie B2; inference share exceeds 25% | Negative result retained; no neural-benefit claim |
| Data boundaries | Authored collections unassigned; public/private expressions evaluation-only; older test ancestry reserved | Cross-registry admission audit before headline claims |
| Native inference / promotion | Optional runtime, no ML framework linked into kernel | Accelerate parity, frozen ablations, family-clustered intervals, no-model regressions |

The active benchmark is `local/benchmark-coverage-v2-r2`. Earlier frozen
registries remain reservation evidence. Active old data, the research venv,
historical garden index and current model files retain their paths. See
[archive receipt](archive_2026-10-23.json) for hashes and relocated paths.
Frozen generators remain versioned to reproduce historical corpora; new jobs
use fresh directories and record their own source/kernel identities.

The [2–4 week execution plan](../docs/SIMPLIFIER_TRAINING_SPRINT.md) targets a
validation network-versus-B2 result by **6 November**, with extended ablations
and a go/no-go decision by **20 November**. Antiderivatives remain deferred;
the designated-variable interface is retained for that later work.

Historical receipts are indexed in the
[archived detailed status](archive/STATUS_2026-10-23_baseline.md).
