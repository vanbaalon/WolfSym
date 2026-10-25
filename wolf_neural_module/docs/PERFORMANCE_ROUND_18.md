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

## Results and decisions

Receipt: [round18_plateau_bridges.json](../reports/round18_plateau_bridges.json).
Implementation commits: `91a51ea`, `e648ec3`. All **416 returned selected paths
replay**: 256 primary memoization requests, 32 separate diagnostics, 32 longer
B2 teachers, 36 conditional oracle probes, 24 fitted-control comparisons and
36 post-hoc repeats including the selected parent. None are frozen-test results.

### Deterministic comparison

| Memoized versus unchanged control | Budget | Wins / ties / losses | Mean root-normalized gain |
|---|---:|---:|---:|
| B2 | 0.1 s | 0 / 31 / 1 | −0.012% |
| B2 | 1 s | 0 / 32 / 0 | 0% |
| Neural | 0.1 s | 1 / 30 / 1 | −0.147% |
| Neural | 1 s | 1 / 31 / 0 | +0.005% |

About **47%** of denominator requests in the one-second memoized arms hit the
cache. This does not translate into a material checked-quality improvement;
three short B2 requests still finish without attempting an action. The
predeclared preservation/quality gate **fails**, so memoization remains optional.
Fixed-work catalogue/trace parity and bounded ownership pass. Do not reinterpret
redundant-work savings as a stronger algebraic simplifier.

### Data quality and neural headroom

**Correction from [round nineteen](PERFORMANCE_ROUND_19.md):** the original
fresh-panel probe used the legacy enumeration profile rather than the search's
audit-lazy profile. All nine experts are available with the audited profile;
recent-target context does not add expert coverage on these cases. The three
exclusions below remain historical probe outcomes, but their attribution to
recent targets was incorrect. Six-state timing numbers remain as recorded.

The 32 long B2 runs yield **nine checked bridges across six components**. Six
leave a non-incumbent frontier branch; eight are one-step and one is two-step.
None requires temporary growth. Recorded B2 attempts between plateau and
breakthrough exceed the known bridge length by 1–151 attempts, but discovery is
offline, so these differences are not claimed runtime speedups.

Six first moves remain in the fresh-root catalogue; three are outside it because
the original search prioritized recently modified targets. They are excluded,
not forcibly inserted. In the six-state conditional oracle probe, forcing known
live bridges versus B2 gives **4 / 1 / 1 at 0.1 s** and **3 / 2 / 1 at 1 s**.
Against the selected neural policy it gives **3 / 1 / 2** and **2 / 3 / 1**.
There is exploitable local headroom, with losses and incomplete coverage.
The selected model ranks two bridge moves **145/204** and **148/148**. The native
frontier and fresh-root candidate catalogues must be distinguished in subsequent
training; an unavailable target cannot be fixed by a better score.

Matched sibling teachers admit six panels in the shared garden, with **39
resolved action targets and three informative panels**. The large Bayes panel
has zero resolved point targets because all continuations are timing-censored.
The new adapter recovers one positive checked-witness constraint there. A
TRAIN-only scan of the existing reference dataset recovers another **47 positive
constraints in eight panels / three components**, reading 17 tensor files and
performing no new algebra. Original tensors and masks are unchanged.

This is evidence for targeted supervision, not adequate breadth for a claimed
general bridge learner. The natural plateau tranche mostly supplies ranking
examples. Expand verified multi-step and growth factories, and evaluate later
endpoints beyond the first breakthrough, rather than multiplying these nine
mostly one-step examples.

### Optional witness-loss learning probe

Both matched fits perform 64 updates on the same six reused TRAIN panels. The
witness-trained checkpoint satisfies its extra lower-bound constraint; the
control leaves a shortfall MSE of **0.0171**. The Bayes bridge's benefit-head rank
is **72/204**, versus **97/204** for the fitted control and 145/204 for the selected
parent. It remains too low to solve this case within the timed allowance: all
three return 6,873 leaves. Satisfying a feasible-value bound is not sufficient
for correct relative ordering or useful budget allocation.

A fresh randomized block repeats the six fitting decisions with the unchanged
parent included:

| Witness-trained versus | Budget | Wins / ties / losses | Mean root-normalized gain |
|---|---:|---:|---:|
| Selected parent | 0.1 s | 4 / 1 / 1 | +1.05% |
| Selected parent | 1 s | 2 / 4 / 0 | +1.44% |
| Matched fitted control | 0.1 s | 0 / 5 / 1 | −0.052% |
| Matched fitted control | 1 s | 2 / 4 / 0 | +14.75% |

The large gain over the fitted control includes a control regression: the
principal-specialisation decision returns 980 with that control, while both
parent and witness model return 122. The actual one-second improvements over
the parent are smaller: **385 → 378** for Erlang and **301 → 277** for Mason.
The short comparison loses three leaves on Wronskian. These are positive local
learning-mechanism results on fitting states, **not held-component transfer,
end-to-end input improvement or established neural advantage**. Do not promote
either experimental checkpoint or sweep the loss weight on these states.

The safe experimental checkpoints are local:
`local/round18-plateau-bridges-v1/floor-probe-v1/{control,floor}`. The selected
round-seven checkpoint and all public defaults stay unchanged. Scripts and raw
reports live under the corresponding collection, `probe-v2`,
`matched-teachers-v1`, `floor-probe-v1` and `floor-confirmation-v1` directories.
The incomplete initial `probe` checkpoint is retained and excluded from receipts.

Final learning qualification passes **691 ON / 559 OFF module tests**, with 132
optional OFF skips, plus the same 99/74 C++ tests, native sanitizers and nine
unchanged default traces. Training uses non-executable checkpoints and
NumPy/MLX float32 parity. Positive witness bounds are cost witnesses, not a
guarantee of completion under live wall-time, growth or memory limits.
Both fitted checkpoints also pass NumPy/C++ parity on all 48 panel feature rows,
with maximum absolute errors below 4.2e-7; the local receipt is
`floor-checkpoint-parity.json` under the bridge pilot directory.

## Next bounded experiment

1. Preserve the actual frontier candidate set in bridge training. Resolve the
   three fresh-root coverage exclusions before learning another root ranker.
2. Mine longer continuations from each plateau and controlled hard constructions,
   reporting multi-step/growth shortages. Keep all variants of an ancestry
   together; extracted research expressions remain evaluation-only.
3. Mix the 47 recoverable old witnesses and new checked routes with the existing
   resolved data. Compare matched updates with/without witness bounds, with
   incumbent/remaining-budget context and separate feasible-value/cost semantics.
   Reserve whole TRAIN components for transfer before any outer validation.
4. Evaluate typed 2–4-step deterministic bridge recipes from these same witnesses
   as a competitor to the learned selector. A recipe must generalize operation
   descriptors and regions, not memorize source IDs or literal symbols.
5. Return to parallel B2/neural portfolios after these choices improve, with
   explicit CPU accounting and the B2 branch's checked incumbent protected.
