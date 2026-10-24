# Where the neural simplifier helps, and where it fails

This analysis changes the next research priority. Preserve the selected policy's
large-expression wins; investigate target choice, missed rational transformations
and budget dependence before another global scheduler or architecture change.
Small regression-error improvements did not justify round eleven's full timing
campaign. That candidate should have faced a decision-quality screening gate.

Evidence: [compact report](../reports/neural_case_analysis_2026-10-25.json), with
hash-linked full local observations. The analysis reads and validates 5,400
existing request artifacts. It runs no new searches and fits no models. Eight
representative selected paths are additionally replayed to resolve their actual
subtree and variable choices. Four diagnostic unit tests pass.

## Comparisons and limits

Keep historical experiments separate:

- Selected round-seven policy versus B2: 100 development roots, three policy
  seeds, two timing blocks, six paired requests per root and allowance.
- Round-eleven decomposed score versus compute-matched legacy: the same roots,
  three seeds, one block, three paired requests per root and allowance.
- Round-eleven sidecar overhead versus the reference: a separate control using
  the same expressions and frozen policy.

These are post-hoc development diagnostics. Recipe slices often contain only
three or four roots; 58 of the 100 roots share the `legacy/bridge_impedance`
ancestry component. Repeats are not independent examples. A winning family name
is not a deployable routing rule, and these inputs remain evaluation-only.
Do not copy their expressions, parameters or held templates into TRAIN.

Positive normalized gain means fewer endpoint leaves as a fraction of original
input LeafCount. It is not a solve rate or a proof of optimality. Selected paths
do not expose every attempted action. Counter associations cannot identify the
first causal decision error; incomplete worker tails are excluded from paired
counter means.

## The selected policy has identifiable strengths

| Slice | Roots | 0.1 s wins / ties / losses | 1 s wins / ties / losses |
|---|---:|---:|---:|
| All inputs | 100 | 187 / 323 / 90 | 125 / 387 / 88 |
| At least 1,000 leaves | 24 | 69 / 57 / 18 | 47 / 73 / 24 |
| 300–999 leaves | 37 | 83 / 97 / 42 | 48 / 124 / 50 |
| Continued-convergent recipes | 10 | 29 / 19 / 12 | 2 / 24 / 34 |
| Projective cross-ratio recipes | 9 | 28 / 18 / 8 | 14 / 34 / 6 |
| Markov stationary-system recipe | 3 | 4 / 2 / 12 | 6 / 0 / 12 |

At 0.1 s, 24 roots win in all six repeats, 12 have wins and ties only, 16 have
losses and possibly ties, five change sign, and 43 always tie. Gains are real
within this cohort and coexist with repeatable failures.

The clearest successes are nested rational/polynomial computations where the
policy discovers productive **factor → collect → Horner** routes early. For
large inputs, the mean gain is 6.84% of original LeafCount at 0.1 s. This is
descriptive and confounded with recipe mix, not evidence that size alone is a
sufficient routing feature.

Examples, identified by unique case-ID prefixes:

| Case | Construction | Input leaves | Mean neural endpoint | Mean B2 endpoint | Evidence |
|---|---|---:|---:|---:|---|
| `02dae91acd85` | Series reversion | 1,402 | 843.3 | 1,400.0 | All six short-budget runs win; representative neural path factors, collects and uses Horner twice |
| `115152d6e9b8` | Continued convergents | 2,410 | 476.3 | 1,599.5 | All six short-budget runs win; representative path also recombines a selected term subset |
| `01d337881b0b` | Buzen convolution | 1,056 | 477.3 | 600.0 | All six one-second runs win; representative neural path reaches eight transformations |

Endpoint means aggregate repeats. Representative paths belong to a single
record near the median gain and need not end at the mean shown above.

## Three concrete failure modes

### 1. Choosing the wrong target despite choosing the right operation

Case `045749b43560` has 714 leaves. A replayed short-budget pair uses
**factor → Horner(x)** on both sides, but obtains different results:

```text
Neural: factor a 180-leaf subtree: 714 → 688
        Horner(x) on a 158-leaf subtree: 688 → 608

B2:     factor the whole input: 714 → 664
        Horner(x) on a 652-leaf subtree: 664 → 433
```

This rules out an explanation based solely on the operation vocabulary. Target
selection needs supervision and diagnosis. It does not yet prove that the
features are insufficient: the existing encoder distinguishes these targets.
Test whether it can learn the distinction on TRAIN before adding geometry.

### 2. A locally attractive form can miss a better rational route

Case `21a3aaf919fc`, a 268-leaf stationary-system expression, returns **46 leaves
under the selected policy versus 33 under B2 in every one of six repeats at
both allowances**. The representative selected paths are:

```text
Neural: factor → Horner(c) → factor_content
        268 → 47 → 47 → 46

B2:     den(factor_content) → apart(b) → factor_content
        → merge_terms(2 terms) → expand → factor
        268 → 52 → 49 → 44 → 37 → 34 → 33
```

The first neural reduction is stronger, but its selected continuation stalls.
The paid-action cap is reached on both sides; more seconds alone does not fix
this example. B2 visits about 34 distinct children versus 19 for neural in these
short-budget repeats. B2 also executes more identity operations, so globally
minimizing no-op count is not a sufficient training objective.

The rejected round-eleven score partially repairs this case: mean endpoint 34,
versus 46 under its matched control, with every seed improving at both budgets.
Its representative route reaches 33 through collection, partial fractions and
subset recombination. The candidate contains a useful local behavior, but its
global regression prevents promotion.

### 3. An early advantage does not imply a good longer search

Continued-convergent recipes change from 29 wins / 12 losses at 0.1 s to two
wins / 34 losses at 1 s. Their mean normalized effect changes from +6.18% to
−0.85%. B2 sometimes catches up or finds a better continuation while the policy
spends its finite action allowance elsewhere. Budget dependence must therefore
be measured, rather than inferred from a short-budget win.

## Why the new global scheduler was particularly damaging

It regresses on several of the selected policy's best slices. At 0.1 s:

| Slice | Roots | Decomposed wins / ties / losses against matched legacy |
|---|---:|---:|
| At least 1,000 leaves | 24 | 6 / 20 / 46 |
| Series reversion, all three variants | 9 | 3 / 1 / 23 |
| Projective cross-ratio recipes | 9 | 0 / 2 / 25 |
| Continued-convergent recipes | 10 | 5 / 7 / 18 |

For the same 2,410-leaf case `115152d6e9b8`, the new score raises the mean
short-budget endpoint from 476.3 to 1,873.3 leaves, losing in all three seeds.
Its representative selected path uses denominator recombination and collection;
the matched legacy path retains the productive factor/collect/Horner sequence.
The experiment changed global pending order, so the preserved action-ranking
head did not preserve these useful trajectories.

In its 96 one-second losses, both arms attempt roughly 503–507 actions on
average. The new score produces about **345 identity results and 48 distinct
children**, versus **187 identities and 69 children** under matched legacy.
This pattern persists after most wall-time pressure has eased. It indicates
unproductive ordering in the bounded search, not merely added inference time.
It remains an association until complete decision histories are captured.

Extra inference alone has a much smaller endpoint effect: at 0.1 s, its control
ties on 84 of 100 roots in every repeat; mean normalized loss is 0.079%, versus
6.26% for the decomposed score against its compute-matched control. The latter
comparison already includes the sidecar work in both arms. Overhead is worth
reducing, but it cannot explain away the scoring regression.

## The training objective explains another part of the failure

Re-evaluating the historically selected heads on TRAIN gives a sharper diagnosis:

- **346 of 63,688** observed action/horizon targets (0.54%) have terminal ratios
  above 16. Under ancestry balancing they carry 0.83% of action weight.
- Those observations account for **84.7–85.1% of weighted joint squared error**
  across the three selected models. The regression task is dominated by rare,
  very large witnessed outputs.
- On TRAIN the models beat the horizon-mean control on each head's MAE. On
  development they fail to beat it on either head. Thus they are learning
  something, but its utility and transfer are poor. This does not establish
  whether data shift, feature loss, target censoring or optimization is the
  dominant cause.

Another raw-MSE fit is not the next experiment. Neither is indiscriminately
adding more examples. Focus the training task on ordering productive alternatives
and preserving checked continuation opportunities; keep large-output and unknown
continuation statuses explicit.

## Revised next-round gates

These gates replace a direct progression from another fit to native timing.
They are proposed research screening conditions, not guarantees of a positive
scientific result. Existing NS-2 promotion conditions remain in force.

1. **Diagnose analogous TRAIN decisions first.** Use a bounded 64-root sample
   across existing TRAIN components, retaining wins and uniform roots alongside
   failures. Capture the actual proposal catalogue and queue decisions. Separate
   a missing action, a wrong subtree/variable, a missed continuation and an
   expensive operation. Keep the exact held cases above for evaluation only.
2. **Establish conditional headroom.** Replay stronger checked teacher paths
   using the deployed catalogue and limits, and perform an explicit research
   oracle-order control on TRAIN. If favorable checked paths cannot improve the
   same runtime within its allowance, repair proposal/search overhead before
   training a model to select them. Oracle guidance is diagnostic, not a
   deployable performance claim.
3. **Test a narrow repair.** Start with target-aware, pairwise continuation
   preferences relative to the frozen policy, using a declared robust/bounded
   loss. Preserve unknown masks and path/domain evidence. Require a small
   memorization test: at least 95% correct ordering on observed TRAIN pairs with
   a declared utility gap of at least 0.01. Failure triggers optimizer/feature
   diagnostics; architecture changes require evidence that current features
   alias decisions. This is an engineering check, not a generalization metric.
4. **Require useful transfer before native changes.** Use component-disjoint
   inner-TRAIN folds to compare decision regret with the frozen policy and cheap
   horizon/operation controls. All three seeds must improve the declared regret
   metric over both controls without sacrificing the saved TRAIN success set.
   Use labels for the actual state/root ratio and remaining depth, rather than
   mixing local and global path objectives. Freeze loss, utility, tie rules and
   censoring treatment before fitting.
5. **Preserve the successful runtime.** Prefer a bounded correction or
   distillation into the existing controller, with explicit abstention and
   protected exploration. Avoid another unconditional replacement of global
   queue priorities. Benchmark fixed-panel inference separately; adding an
   expensive sidecar needs demonstrated benefit exceeding its measured cost.
6. **Run a small repeated TRAIN pilot, then confirm once.** Check both 0.1 and
   1 second, retain wins as regression controls, and include the matched
   computation control when inference changes. Advance only after both budgets
   improve the predeclared paired utility and preserve the saved successes.
   Reserve independent confirmation components by lineage before tuning; the
   repeatedly inspected 100 development roots cannot provide confirmation.

This sequence aims for a specific repair with measured preserved strengths.
If its cheap gates fail, stop that candidate and record the reason. A promise
of a positive neural result would be misleading; a better next decision is
within our control.

## Reproduction

```sh
export PYTHONPATH=".build/packages/round11/on:wolf_neural_module/src:.build/legacy/build-neural-priorities-dependencies"
wolf_neural_module/local/venv/bin/python wolf_neural_module/scripts/analyze_neural_cases.py --output "$PWD/wolf_neural_module/local/case-analysis-repeat-v1/full.json" --summary "$PWD/wolf_neural_module/local/case-analysis-repeat-v1/summary.json"
```

The runner verifies the original receipts and observation hashes, preserves
experiment identities and refuses to overwrite analysis outputs. The full local
report contains every case; only a compact summary is added to Git.
