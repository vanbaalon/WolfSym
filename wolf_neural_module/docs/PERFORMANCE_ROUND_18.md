# Round eighteen: delayed-breakthrough data and stronger deterministic plumbing

The user requests a stronger overall simplifier and continued neural work,
especially learning a shortcut from B2 plateaus to later improvements. Implement
a checked data source for those decisions alongside a deterministic optimization.
Do not treat more expressions, more graph states or less algebra work as evidence
of better checked solutions.

## Deterministic intervention

Native **0.3.9** adds opt-in `Session.proposal_memoization(True)` and isolated
`DeadlineSolver(..., proposal_memoization=True)`. Reuse successful denominator
analysis across unchanged terms and targets while enumerating related states.
This preserves transformations and catalogue ordering; it is not a new algebraic
rule or forced primitive move. The feature defaults off.

Cache keys and outputs retain owning expression handles, including context.
Count both input and output graphs conservatively. The cache uses at most one
eighth of the existing session cache allowance and shares its overall bound.
It is cleared/resettable; oversized entries are skipped. Exceptions/timeouts
are never stored as mathematical impossibility. Report calls, cache hits and
retained bytes separately from quality.

The initial native test passes 15 assertions: identical catalogues, equal
fixed-action traces/results, reset and a tiny-cache fallback. Python checks cover
the isolated protocol and explicit opt-in. Compare B2 and the current neural
policy with and without memoization, holding actions, checkpoint and budgets
fixed. No model fit or default change is part of this intervention.

## Neural bridge data

`learning/plateau_bridges.py` mines a continuous observed event prefix. A plateau
requires 32 attempts and 50 ms without a strict incumbent improvement. Retain a
subsequent improvement of at least 2% of original input LeafCount. Thresholds
select timing-dependent TRAIN observations; they are not convergence proofs.

The eventual successful path can leave an older frontier branch, rather than
the incumbent. Find a source and action that were actually available at the
plateau boundary and attempted afterwards. Exclude in-flight breakthroughs and
missing paths. Missing trace events terminate the usable prefix, never produce
negative labels. Keep at most two bridges per root, ordered by observed gain.

Replay the complete original path. Every exported edge gets exact kernel equality
and independent evaluation; independently check the root-to-endpoint equality.
Keep original guards, typed argument identities and ancestry. Rebind the teacher
continuation to the derived decision state's recorded domain. Preserve the
root-to-decision prefix as provenance. Unknown alternatives remain unknown.

Exports are candidate teacher rows for the existing matched-sibling continuation
engine, not automatically admitted policy targets. A timing-selected path is a
best-known feasible route, not an optimum, and replay excludes discovery. Count
one-step, multi-step, temporary-growth and non-incumbent-frontier bridges
separately. Root count, route count and independent ancestry are different metrics.

## Frozen pilot and gates

[performance_round18.json](../configs/performance_round18.json) selects the two
largest of the four existing prepared inputs per owned TRAIN ancestry component:
**32 inputs / 16 components**, with no new outcomes consulted. This reuses TRAIN
data and adds no independent ancestry. The selected round-seven seed-zero model
and legacy proposals remain controls. No notebook/research expression, outer
validation or frozen test is used.

The memoization screen has four arms, 0.1/1 second budgets, one randomized block:
**256 untraced requests**, plus **32 separate diagnostic requests** on four roots.
Before a default change, require equal fixed-work behaviour, bounded ownership,
positive mean checked-quality gain and no lost endpoints for B2 and policy at
both budgets. Reducing denominator calls alone does not pass this gate.

The data pilot runs unchanged B2 for three seconds, with 2,048 actions, 128 states,
depth 12 and the same target/subset/term bounds. Those longer teacher allowances
are reported separately from the short solver comparison. It checkpoints each
root and retains all 32 returned paths. Every bridge requires checked replay.
An equality disagreement quarantines the affected output and stops collection;
inconclusive resource-limited audits remain unadmitted.

Run `scripts/plateau_bridge_pilot.py --output ... --seconds 900` for collection.
Its `--probe` mode checks fresh-root candidate correspondence, the selected
policy's first-bridge ranking, and B2/policy/offline-oracle search at 0.1/1 second
on admitted decision states. The oracle can only prioritize live actions. This
is post-hoc conditional headroom: teacher discovery and source-prefix execution
are excluded, so it is not an end-to-end shortcut or neural speedup claim.

## Qualification

**99 ON / 74 OFF C++ tests**, **687 ON module tests**, and **555 OFF with 132
optional skips** pass. ASan/UBSan and TSan each pass **5,568 assertions in 25 native
cases**. Nine default B2 fixed-work traces remain identical. Native-only linkage
uses dynamic FLINT without Python, nanobind or MLX. Logs/source manifest:
`local/round18-qualification-v1`. No fresh wheels or moving-parent qualification.

## Learning strategy after this pilot

1. Collect natural delayed B2 improvements, including the actual available
   frontier source, incumbent cost, stale work and remaining time. Use checked
   route replay only as an expert witness, not a deployable oracle.
2. Mix these with verified difficulty constructions and student failures.
   If natural B2 traces supply mostly one-step, monotone routes, target hard
   multi-step and temporary-growth factories explicitly instead of cloning more
   easy seeds. Existing authored multi-step constructions are a candidate source
   only through their established TRAIN partitions and fresh replay/overlap checks.
3. Build matched sibling continuations with equal action/state/depth/time
   allowances. Mask missing continuations and censored timings. Use separate
   terminal-quality, feasible-within-budget and operation-cost targets.
4. First test whether an offline ordering oracle can exploit the new routes
   within deployment bounds. Then compare the selected model with a matched
   bridge-data update, retaining the base mixture. Keep construction components
   together; use inner-TRAIN transfer before outer validation. A larger network
   needs evidence that existing features cannot represent the preferences.
5. Mine reusable 2–4-step typed recipes from successful routes as a deterministic
   competitor as well as neural supervision. Instantiate from live catalogues
   and check every edge; do not copy literal target/symbol identities into rules.
   Compare recipe selection, neural guidance and B2 under explicit total compute.

The next neural objective is useful checked progress relative to the current
incumbent and remaining allowance. The network should learn which delayed route
is worth opening, including temporarily larger states. No claim that a plateau
means B2 can never improve, or that a GPU executes the symbolic transformations.

## Follow-up: preserve checked value witnesses after teacher timeouts

The six live-catalogue bridge decisions were passed through the existing
matched-sibling teacher engine, with eight candidates, 32 actions, depth six,
96 states and three seconds per branch. All expression graphs stay in the one
shared garden. Five panels have 39 resolved actions; only three panels have
informative relative targets. Every continuation on the large Bayes panel is
timing-censored, despite a checked useful endpoint from its proposed bridge.

Add versioned `learning/witness_floors.py`. For an admitted `timing_censored`
observation with a checked first action and a positive verified feasible-route
benefit, derive a **lower bound** on the best reachable benefit. Existing tensors
and point/ranking masks remain unchanged. Unknown, failed and unexecuted actions
produce no bound. Retain terminal and NS-2 bounds separately. These are reachable
cost bounds under recorded action/depth limits, **not wall-time feasibility
predictions**; latency still needs measurement and separate cost supervision.

The optional loss is `mean(max(bound - predicted_benefit, 0)^2)` on floor masks.
It never pushes a prediction down to a weak teacher's bound and never uses the
bound to label other actions bad. `controller.loss` and the resumable MLX trainer
accept `witness_floor_weight=0` by default. A checkpoint records the explicit
opt-in weight. Inference architecture and the selected checkpoint are unchanged.
NumPy/MLX parity, one-sided gradients and unknown-mask behaviour are tested.

This pilot supplies one additional positive witness constraint on top of the
39 resolved action observations. A **matched 64-update warm-start probe** compares
floor weight zero and one on the same six panels, with AdamW at 3e-4, weight decay
0.01, a 0.01 anchor to parent predictions, fixed cost/stop heads and no stochastic
sampling. Both start from the same selected checkpoint. Report fitting-state
rankings and 24 replayed timed requests separately. This is TRAIN memorization
and loss-mechanism evidence, not held-family transfer or promotion. The weight is
fixed before the probe; no sweep follows its outcome.

Full learning qualification uses `local/round18-floors-qualification-v1`, with the
same native source and binary as the original qualification and fresh Python
source/test identities. `scripts/plateau_bridge_pilot.py --floor-probe` owns the
diagnostic fit and its safe checkpoints. Historical collector and probe script
snapshots remain under their local `sources/` directories; raw observations are
immutable.
