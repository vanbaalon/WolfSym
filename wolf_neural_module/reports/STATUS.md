# Neural simplifier: consolidated status — 26 October 2026

We have a checked scalar-rational search platform and a small controller that
now fits its targeted examples reliably. **Its prospective fresh-ranking check
does not pass; complete-solver benefit over B2 remains unestablished.**
No neural model is production-promoted. Deterministic search remains the
ordinary path; learned policies require explicit selection.

This is the current snapshot, not a chronological task queue. The
[active plan](../docs/SIMPLIFIER_TRAINING_SPRINT.md) sets the next decisions.
[Round-by-round evidence](../docs/PERFORMANCE_ROUND_19.md) and
[immutable receipts](history.jsonl) retain earlier positive and negative results.
The [latest prospective check](../docs/PERFORMANCE_ROUND_25.md) is round 25.
NS-2 v2.1 still governs scope and acceptance; local fitting success does not
complete its data, ablation, transfer, Mathematica or production gates.

## What works

| Capability | Implemented and checked | Practical limit |
|---|---|---|
| Deterministic rational simplification | Optional native B0–B4, Python reference, typed subexpression actions, subset merging, collection, bounded partial fractions and Horner form | Initial domain is scalar rational functions over Q; configured budgets/catalogues bound search |
| Mathematical checking | Exact operation checks and rebuilding, domain-bearing actions, trace replay, independent endpoint arithmetic and sampled modular checks | Modular agreement is a bug detector; experimental results are not production certificates |
| Search control | Lazy pending actions, owning caches, plateau handoff, attempt caps and retries exist as research options | Several changes win on individual cases but fail broader preservation gates; they remain opt-in |
| Data and learning pipeline | Persistent checked graphs, deterministic teachers, censoring, explicit ancestry/admission, safe checkpoints and resumable MLX training | Raw expression counts are not admitted, independent decision coverage |
| Small native controller | NumPy/MLX/native inference parity; latest three-seed fitting and retention tolerance passes | Its newest checkpoints are diagnostic-only and the search loader rejects them |
| Larger graph model | A 462,517-parameter ns-s encoder/training prototype exists | Historical engineering comparisons do not establish neural benefit; full ns-s native inference remains pending |

A checked parent B2 adapter also exists. Parent search and the module's learned
lazy frontier are **not fully consolidated**; current-parent qualification is
still required before product integration. Recent experiments use the isolated
native runtime 0.3.10, not a certification of the moving parent tree.

## What the latest result actually establishes

The frozen fitting view contains **103 decision frames from 27 mathematical
roots, nine ancestry components and fourteen declared mechanism groups**.
It provides **173 resolved action returns on 52 frames**, plus proof-backed
feasible bounds. Multiple frames and actions share roots; these are not 103
independent problem families.

The latest controller has **9,150 total parameters** and is a conditional
linear ranker on 413 arithmetic/structural features. It is distinct from the
older full ns-s graph network. In this experiment only benefit/policy
parameters train; cost, stop and semantic parameters remain frozen.

Zero benefit initialization plus complete shuffled epochs passes the frozen
mean-regret/old-fitting-retention tolerance in all three seeds:
**0.00250 / 0.00367 / 0.00367**. Residual per-case regret reaches 0.02 and each
model selects an unresolved action on two of 25 targeted panels. These are
known-only **fitting scores**, not expression-size or speed improvements.
The [recipe and all three checkpoints](../configs/round24_stable_fitting_recipe.json)
were frozen before round-25 validation and remain unchanged.
[Fitting evidence](round24_training_stability.json).

## What has failed or remains unproved

- **Fresh ranking of the new recipe does not pass.** Round 25 freezes 44 unused
  roots, with 17 matching trained mechanisms. Their three known-only model
  regrets are 0.04124 / 0.07416 / 0.03366, versus 0.03711 for catalogue order
  (lower is better). The primary component-clustered advantage over catalogue
  order is -0.00583, interval [-0.05548, 0.04701], on 16 complete roots; one
  selected model action remains unresolved. The other 27 inputs challenge unseen
  mechanisms, where fitting-only operation priors outperform all three models.
  This is ranking evidence, not a complete-solver comparison.
  [Latest receipt](round25_fresh_ranking.json). The
  [older fresh check](round21_contrast_coverage.json) also failed its gate.
- **Overall solver advantage is unproved.** An older model's high-ceiling
  confirmation gained about 2.09% at 0.1 s and 1.04% at 1 s, but both clustered
  intervals included zero. These are not results for the new candidate.
  [Search evidence](round19_fresh_confirmation.json).
- **A hybrid is not automatically no-worse at equal time.** It can retain the
  best checked incumbent, but neural work and other algebra compete with the
  allowance of a full-budget B2 run. Plateau handoff, blanket attempt caps and
  retries have mixed outcomes; none supplies a general preservation guarantee.
- **Broad CAS claims are unsupported.** No completed headline Mathematica,
  independent real-input or general symbolic-integration result exists for this
  learner. Common-denominator goal support in the solver is not evidence that
  the current LeafCount-trained controller learns that goal.
- **The large corpus gates are open.** Authored collections, notebook archives
  and converted files are useful sources, not automatic training admission.
  Research/book/notebook expressions remain evaluation-only in the current plan.

## What we learned

Useful supervision needs constructor **mechanism**, mathematical root,
representation, target location and action coverage. Two flat-elimination roots
could not represent nested elimination or coordinate pullback. Root-only probes
also missed a useful numerator operation at a proper subexpression. Correcting
both supplied eight wins in each factoring direction. More random expressions
or equivalent forms of the same roots would not have repaired those gaps.
[Data and location evidence](round22_factoring_probes.json),
[admission and local traces](round23_mechanism_training.json).

Automatic checked transformation graphs are a useful teacher source. They give
feasible continuations and preferences, not globally shortest paths or global
minimum LeafCount. Unexecuted alternatives remain unknown. The current model
can fit the informative table; a larger encoder is not the next justified step.

The new fitting-only support audit supplies a concrete diagnosis to test:
124 of 173 resolved returns concern root/local factoring or proper numerator/
denominator factoring. Root and proper Horner each have only one resolved
example; proper together also has one. Fresh failures include selecting those
poorly supervised moves instead of a successful root factor. This suggests
insufficient competing-action coverage, without proving a single causal cause.
Most repeated primary choices match catalogue order's endpoint size, but 15
are larger, three smaller and one unresolved. These are 51 repeated model
choices across 17 roots, not independent families or online solver outputs.

## Realistic prospects

The strongest near-term neural hypothesis is cheap selection of a useful
target/operation or short bridge when deterministic search spends its budget
on unproductive alternatives. Checked continuations from difficult B2 cases
can supervise that choice. This is an optimization aid whose value must be
measured against the search work it displaces; it is not established by a
low training loss or by generating a valid simplification path.

Deterministic rational actions, checked replay and search profiling remain
useful even if that hypothesis fails. A broader graph model or larger corpus
becomes worthwhile when a specific representation/coverage limitation is
demonstrated. General symbolic simplification and antiderivatives need their
own domain semantics, transformations and evaluation beyond this scalar pilot.

## Immediate decision sequence

1. **Fresh check completed; no whole-solver run starts.** All 44 round-25 roots
   are retired to evaluation-only status. Preserve the frozen failed gate.
2. **One bounded fitting-only coverage repair remains available.** Reuse existing
   fitting roots to teach broader competing-action panels, including harmful
   moves and proper targets. Freeze a matched three-seed control before new
   labels; avoid a new architecture, loss sweep or bulk collection.
3. **Confirm or stop.** Only adequate fitting/retention permits genuinely fresh
   confirmation. Only convincing fresh ranking permits an equal-time B2 search
   comparison. A second confirmation failure stops this recipe's expansion.

Pause large-model training, bulk collection and new corpus frameworks until
these questions are answered. Preserve existing data, checkpoints and receipts.
Antiderivatives remain a separate later project. The realistic near-term
outcome is a defensible narrow neural result or a useful negative result with
an improved deterministic product. A general CAS replacement is outside this
commitment.

## Qualification and source of truth

Latest module checks: **765 native-enabled / 609 native-disabled tests pass**,
with 156 optional skips. Round 25 records 31,152 exact edge checks, 1,331
independent node checks, 1,505 sampled modular agreements and no quarantines.
The preceding **18,432 NumPy/MLX/native prediction rows** agree; exact resume
covers the selected sampler and initializer. These establish
engineering reliability, not learning benefit. See the
[stability receipt](round24_training_stability.json) and the
[governing acceptance criteria](../docs/NEURAL_SIMPLIFIER_PLAN_V2.md#11-targets-and-gates).
