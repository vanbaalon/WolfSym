# Neural simplifier: consolidated status — 26 October 2026

We have a checked scalar-rational search platform and a small controller that
now fits its targeted examples reliably. **Its prospective fresh-ranking check
does not pass after the one bounded repair; this recipe's expansion is stopped.**
No neural model is production-promoted. Deterministic search remains the
ordinary path; learned policies require explicit selection.

This is the current snapshot, not a chronological task queue. The
[active plan](../docs/SIMPLIFIER_TRAINING_SPRINT.md) sets the next decisions.
[Round-by-round evidence](../docs/PERFORMANCE_ROUND_19.md) and
[immutable receipts](history.jsonl) retain earlier positive and negative results.
The [latest repair and prospective check](../docs/PERFORMANCE_ROUND_26.md) is round 26.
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

The repaired fitting view contains **123 tensor decision frames from 27 mathematical
roots, nine ancestry components and fourteen declared mechanism groups**.
It provides **372 resolved return observations on 69 frames**, plus proof-backed
feasible bounds. Multiple frames and actions share roots; these are not 123
independent problem families.

The latest controller has **9,150 total parameters** and is a conditional
linear ranker on 413 arithmetic/structural features. It is distinct from the
older full ns-s graph network. In this experiment only benefit/policy
parameters train; cost, stop and semantic parameters remain frozen.

The bounded repair adds 199 resolved returns from 22 nominated panels, of
which twenty have tensors and seventeen have resolved returns. All three
models pass new mean-regret and original-fitting retention tolerances:
new known-action regret is **0.006884** for each seed; old-view regrets are
0.006109 / 0.005628 / 0.005013. Each arm uses 320 updates per seed. New-panel
live choices remain unresolved on 3 / 4 / 4 panels. These are **fitting scores**,
not expression-size or speed improvements. The
[repaired recipe and all three checkpoints](../configs/round26_repaired_recipe.json)
were frozen before confirmation. [Evidence](round26_coverage_repair.json).

## What has failed or remains unproved

- **Fresh ranking after the repair does not pass.** Round 26 freezes 44 unused
  roots, with 28 matching trained mechanisms. Their three known-only model
  regrets are 0.04816 / 0.03416 / 0.11097, versus **0.03092 for operation priors**
  (lower is better). The primary component-clustered advantage over those priors
  is -0.05172, interval [-0.15272, 0.00306], on 23 complete paired roots.
  Primary model choices remain unresolved on 4 / 5 / 5 inputs. Catalogue-order
  advantage also lacks positive interval support; one model seed has negative
  mean advantage. On sixteen unseen-mechanism challenges, operation priors again
  have lower known-only regret than every model. This is ranking evidence, not
  a complete-solver comparison. [Latest receipt](round26_coverage_repair.json).
  The [preceding fresh check](round25_fresh_ranking.json) also failed its gate.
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
can fit the informative table; that does not establish generalization.

Round 25's support audit found that 124 of 173 resolved returns concerned
factoring and named alternatives had only one example each. The bounded repair
adds thirteen proper Horner and eighteen proper together returns, with only
one new root Horner resolved. Fitting improves substantially, but confirmation
still fails. Competing-action coverage was a real fitting limitation; it was
not a sufficient explanation or remedy for transfer. More parameter variants
or a larger network are not justified by the fitting result alone.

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

1. **Stop this recipe's expansion.** The repair and its single confirmation are
   complete. Preserve all controls and failures; retire the latest 44 inputs
   alongside earlier inspected cohorts. No whole-solver comparison starts.
2. **Prioritize the checked deterministic product.** Consolidate parent/module
   search, profile real bottlenecks and qualify current-parent integration.
3. **Require a separate neural design before more training.** Diagnose feature
   aliases, independent-root coverage, teacher limits and timed decision headroom; include the strong
   operation-prior control. Do not automatically expand the corpus or model.

Pause large-model training, bulk collection and new corpus frameworks until
these questions are answered. Preserve existing data, checkpoints and receipts.
Antiderivatives remain a separate later project. The realistic near-term
outcome is a defensible narrow neural result or a useful negative result with
an improved deterministic product. A general CAS replacement is outside this
commitment.

## Qualification and source of truth

Latest module checks: **773 native-enabled / 617 native-disabled tests pass**,
with 156 optional skips. Round 26 records 41,390 exact edge checks across fitting
and confirmation stores, 1,688 independent node checks, 2,141 sampled modular
agreements and no quarantines. All **8,856 NumPy/MLX/native prediction rows**
and 738 panel rankings agree; inherited heads and original completed controls
remain unchanged. Exact resume covers the sampler and initializer. These establish
engineering reliability, not learning benefit. See the
[repair/confirmation receipt](round26_coverage_repair.json) and the
[governing acceptance criteria](../docs/NEURAL_SIMPLIFIER_PLAN_V2.md#11-targets-and-gates).
