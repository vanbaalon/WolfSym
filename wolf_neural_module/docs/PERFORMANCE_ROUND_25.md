# Round 25: prospective ranking of the frozen fitting recipe

26 October 2026. This is the first decision in the consolidated simplifier
plan. No optimizer updates, checkpoint selection or production promotion occur.
The three final round-24 zero-initialized/full-epoch checkpoints stay diagnostic.

## Protocol frozen before outcomes

[Configuration](../configs/round25_fresh_ranking.json) pins the fitting view,
recipe, retired cohorts, ancestry registry and screened owned constructors.
The existing metadata-only fresh selector runs twice, excluding previous roots,
known equivalences, both retired cohorts and reserved partition keys. No
expression decoding, teacher execution or model scoring selects the cohort.

Preflight freezes **44 inputs**: 26 at 100–299 leaves, ten at 300–999 and eight
at 1,000–10,000. The unavailable Wronskian group accounts for four unfilled
slots. **Seventeen inputs match trained mechanisms**, spanning eight ancestry
components and nine mechanism signatures; their sizes are 9 / 7 / 1 in the
same strata. The remaining 27 are unseen-mechanism challenges. They cannot
inflate the primary sample or establish template transfer. All 44 inputs are
evaluation-only after inspection. No replacement for screening/teacher failures.

Panels contain at most twelve live actions, nominated without outcomes: root
factoring controls, matched controls at the largest eligible proper rational
and polynomial targets, then typed-operation/target-role diversity and hash
order. The checked sibling teacher uses the same selected-plus-continuation
allowance for every action: two seconds, depth eight, 512 actions, and 192
total graph states shared across the panel. Resulting returns are best known,
not global minima. Exact edge and independent endpoint checks remain required.
Candidate catalogue/conditions are re-enumerated before execution.

Compare all three frozen models against constant scores, resolved fitting-only
operation means and native local-catalogue order. Scores use the existing
quantization and action-ID tie rule. Report known-only regret separately from
actual unmasked winner outcomes, unresolved actions and missing roots. Report
trained/unseen mechanism, size, component and mechanism breakdowns.

The primary metric is paired live-choice NS2 regret advantage on trained-
mechanism instances. Average model seeds within each root, then roots within
the frozen ancestry group. Bootstrap whole groups, 4,000 draws with seed 25.
All baseline comparisons require a positive lower 95% interval, positive mean
for every model seed, twelve complete roots and four groups. Any unresolved
selected pair or missing tensor root blocks advancement. This is an exploratory
ranking gate; it does not establish full-solver or independent-template benefit.

## Reproduction

Run from the parent repository with the isolated runtime 0.3.10:

```sh
MLX_ENABLE_TF32=0 \
PYTHONPATH='.build/packages/round19/on:wolf_neural_module/src:.build/legacy/build-neural-priorities-dependencies' \
wolf_neural_module/local/venv/bin/python -m wolfsymb_neural.learning.fresh_ranking \
  --config wolf_neural_module/configs/round25_fresh_ranking.json \
  --output wolf_neural_module/local/round25-fresh-ranking-v1 \
  --seconds 900
```

Add `--preflight` to freeze/check metadata only. Resume the same bounded job
without changing sources, inputs or protocol. Four teacher workers, one FLINT
thread each; no notebook execution or new collection. Existing evaluation-only
load guards and diagnostic policy rejection remain intact.

If ranking fails or remains inconclusive, no whole-solver experiment starts.
Retain the result and diagnose on fitting data before considering the one
bounded repair allowed by the consolidated plan.

## Completed result: advancement gate not passed

[Receipt](../reports/round25_fresh_ranking.json) pins the cohort, detailed report,
models and fitting-only support audit. All 44 roots produce tensor panels;
474 of 528 candidate returns resolve. Forty panels have at least one resolved
return. No optimizer updates, model selection or whole-solver comparison ran.

| Known-only NS2 ranking regret, lower is better | Trained mechanisms: 17 roots | Unseen mechanisms: 27 roots |
|---|---:|---:|
| Constant scores | 0.11399 | 0.30494 |
| Fitting-only operation means | 0.09723 | **0.04141** |
| Deterministic catalogue order | 0.03711 | 0.93145 |
| Frozen model seed 0 | 0.04124 | 0.22072 |
| Frozen model seed 1 | 0.07416 | 0.21724 |
| Frozen model seed 2 | 0.03366 | 0.32908 |

These descriptive means condition on known actions; they are not solver
LeafCount gains. The primary live-choice analysis retains unknowns. Sixteen
trained-mechanism roots have all three model choices resolved, spanning eight
components; one seed-zero choice on the seventeenth root is unresolved.
Component-clustered model advantages over controls are:

| Control | Mean regret advantage | 95% component interval |
|---|---:|---|
| Constant scores | +0.04302 | [-0.00152, +0.11320] |
| Operation means | +0.03200 | [-0.00304, +0.09547] |
| Catalogue order | -0.00583 | [-0.05548, +0.04701] |

Every interval includes zero. Model seeds zero and one also have negative mean
advantage over catalogue order. The unresolved choice independently blocks the
declared gate. Neither selecting seed two nor dropping unknowns clears it.

## Failure analysis and bounded next step

Post-hoc inspection finds Mason-gain cases choosing proper Horner/collection or
denominator rewrites instead of a better root factor. On one coordinate-pullback
input, seed one selects proper together while the other seeds select root
factor correctly. All three select a costly root Horner continuation on one
unseen annuity input. These are descriptive diagnoses, not new primary metrics.

Among the 51 repeated primary model choices, NS2 cost beats catalogue order
three times, ties nine times and loses 38 times, with one unknown. For endpoint
LeafCount alone, three are smaller, 32 equal, fifteen larger and one unknown.
Many NS2 differences thus concern route cost; some concern actual endpoint
size. These counts repeat models on the same roots and are not independent
families. Forced-action continuation regret can exceed one when a move grows
the expression; this does not mean an anytime solver would discard its incumbent.

A separate fitting-only audit reads no evaluation tensors or outcomes:
124 of 173 resolved returns concern root/local factor or proper numerator/
denominator factor. Root Horner, proper Horner and proper together each have
only one resolved example. Positive feasible bounds add supervision but do not
resolve competing alternatives. This supports a concrete coverage-repair
hypothesis; it does not prove that data alone will solve generalization.

The next step is the **one** bounded fitting-only repair in the
[active plan](SIMPLIFIER_TRAINING_SPRINT.md#current-decision-after-round-25):
broader checked competing-action panels on existing fitting roots, matched
hidden/visible labels, three seeds and no architecture/loss sweep. All 44
inspected roots remain evaluation-only. A metadata-only check confirms that
unused confirmation instances remain available; no future expression or score
has been inspected. Stop this recipe's expansion if the bounded repair or its
next genuinely fresh confirmation fails.

## Qualification

The teacher store has 44 families, 1,331 states and 31,152 edges, with zero
unchecked edges or quarantines. It records 31,152 passed exact edge checks,
1,331 passed independent node checks and 1,505 sampled modular agreements.
Timing/resource limits remain explicit in the stored attempts and masks.

All **765 ON / 609 OFF tests pass**, with 156 optional OFF skips. Frozen model
hashes are unchanged. This uses the isolated runtime 0.3.10 and does not qualify
the moving parent tree. No production promotion or neural solver-benefit claim.
