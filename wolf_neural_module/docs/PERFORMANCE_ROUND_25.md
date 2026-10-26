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
