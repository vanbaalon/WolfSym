# Round 26: one bounded fitting-only action-coverage repair

26 October 2026. This consumes the single bounded repair allowed after
[round 25](PERFORMANCE_ROUND_25.md). It does not start another model/loss sweep.
All inspected validation cohorts, including all 44 round-25 roots, remain
evaluation-only. No future confirmation expression or outcome is opened here.

## Frozen protocol

[Configuration](../configs/round26_coverage_repair.json) pins the original
103-frame fitting view, screened owned roots, frozen parent models, ancestry
partition and retired-cohort metadata. Selection takes at most twelve existing
fitting roots, round robin through frozen fit components, then by hashed IDs.
Each supplies its original constructor and at most one distinct stored checked
prefix. Prefixes retain their remaining depth/action limits; these are local
source decisions, not resumed timed searches from the original root.

Preflight yields **twelve roots in nine fitting components, 22 panels and 264
proposed actions**. Original constructors are rescreened; prefixes use the
existing read-only graph archive and bounded content-addressed blob reader.
Source identities, guards, checked ancestry and retired-equivalence keys are
validated. No new mathematical roots or independent ancestry are claimed.

Keep round-25 root/proper factoring controls. A nomination-only audit found
that the original hashed fill missed available root Horner, so before any new
teacher/model outcomes we reserved remaining slots for available root Horner,
largest proper Horner and largest proper together. All are live catalogue
actions; no unsupported action is inserted. The final nomination contains two
root Horner, eighteen proper Horner and 24 proper together comparisons. Fill
remaining slots from the original outcome-independent nomination. The separate
fresh-confirmation protocol is unchanged.

Checked sibling teachers retain two seconds per selected-plus-continuation
branch, depth at most eight, 512 actions and at most 192 states per panel.
Four workers use one FLINT thread each. Unknown/timing-limited operations stay
masked; every admitted edge and endpoint keeps its required separate checks.

Before fitting, require twelve resolved panels in six components, 36 resolved
non-factoring returns and eight non-factoring operation/wrapper/root-role
signatures with at least two observations each. Report shortages and stop if
this fails; do not keep extending the batch.

Build matched hidden-new-label and visible-label views. Both receive identical
feature rows and original feasible floors; new resolved returns and new
timing-censored feasible bounds are hidden in the control. Preserve all original tensors. Train all three scratch seeds
with the frozen small controller, zero benefit initialization, complete shuffled
epochs, twenty epochs, batch eight, original NS2 loss and positive-floor weight.
Only benefit/policy weights train; cost, stop and semantic heads stay fixed.
The combined view determines the same number of updates in both arms. Use
final checkpoints, never best epochs/seeds. Check identical sampler RNG state.

Every visible seed must have new known-action fitting regret at most 0.01.
Old-view regret must stay within 0.01 of **both** its paired hidden control and
same-seed frozen parent. Unknown live choices are reported separately. Adequate
fitting/retention permits one genuinely fresh confirmation; it establishes no
search or generalization benefit. Failure stops expansion of this recipe.

## Reproduction

Run from the parent repository, using the isolated native runtime 0.3.10:

```sh
MLX_ENABLE_TF32=0 \
PYTHONPATH='.build/packages/round19/on:wolf_neural_module/src:.build/legacy/build-neural-priorities-dependencies' \
wolf_neural_module/local/venv/bin/python -m wolfsymb_neural.learning.coverage_repair \
  --config wolf_neural_module/configs/round26_coverage_repair.json \
  --output wolf_neural_module/local/round26-coverage-repair-v3 \
  --source-amendment wolf_neural_module/configs/round26_assertion_amendment.json \
  --seconds 900
```

`--preflight` prepares checked sources and nominations without executing new
teacher actions or training. The same bounded job resumes with immutable pins.
Checkpoints remain diagnostic and rejected by normal search policy loading.

## Explicit assertion correction before visible-model fitting

The teacher batch clears its frozen coverage gate: seventeen resolved panels
in eight components, 199 resolved returns, seventy non-factoring returns and
thirteen repeated non-factoring signatures. No teacher allowance or selection
was extended. Three hidden controls completed before an overbroad assertion
stopped the driver, before any visible fit. It compared new witness floors as
well as inherited ones, although new timing-censored witnesses are new labels
and are deliberately hidden in the control.

The [source-only amendment](../configs/round26_assertion_amendment.json) corrects
that assertion and preserves the completed teacher manifest and all three
control hashes. Inputs, labels, training settings, gate and seeds are unchanged.
It preserves the original execution identity and adds a separately pinned
amendment, rejecting changes to data, protocol, teacher or trainer. Completed
teachers are read without rerunning them or changing their timed observations.
Regression checks cover inherited-floor preservation and explicit source-only
resume. This is an engineering correction, not another fitting recipe.

## Fitting result and frozen confirmation

All three visible final models pass the unchanged fitting/retention gate.
Their new-panel known-action regret is 0.006884 for each seed; old-view regrets
are 0.006109 / 0.005628 / 0.005013. Paired hidden controls score
0.165583 / 0.180718 / 0.180718 on the new panels. Both arms use 320 updates per
model, matching sampler RNG and the same 123 tensor-bearing fitting frames.
Twenty of 22 new panels have tensors; seventeen have resolved returns. Missing
and masked records remain in the teacher manifest, with no replacements.

New resolved supervision includes thirteen proper Horner and eighteen proper
together returns. Only one root Horner resolves, so that coverage remains
limited. This is fitting adequacy, not evidence of generalization or a better
complete solver. All six checkpoints remain diagnostic.

All 8,856 NumPy/MLX/native prediction rows pass float32 tolerances and all 738
panel rankings agree. Frozen heads, completed-control hashes and the original
teacher manifest remain unchanged. Full module checks pass 773 ON / 617 OFF,
with 156 optional OFF skips, on the isolated runtime.

[The repaired recipe](../configs/round26_repaired_recipe.json) freezes all three
visible final checkpoints before further validation. The
[single fresh confirmation](../configs/round26_repaired_confirmation.json)
uses the original round-25 panel, metric, baseline and gate definitions, with
all earlier cohorts excluded. Metadata preflight selects 44 unused roots:
25 / 9 / 10 in the three size strata. Twenty-eight match trained mechanisms,
covering eight components and thirteen signatures, with primary sizes
14 / 6 / 8; sixteen are unseen-mechanism challenges. This remains within familiar
ancestry, not independent template transfer. No hyperparameter or seed selection
follows its outcomes; another failed confirmation stops this recipe's expansion.

Use `wolfsymb_neural.learning.fresh_ranking` with
`configs/round26_repaired_confirmation.json`, output
`local/round26-repaired-confirmation-v1`, the same isolated environment and
`--seconds 900`. Its metadata plan was frozen before teacher/model outcomes.
