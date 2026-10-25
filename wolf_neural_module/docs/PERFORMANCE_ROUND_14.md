# Round fourteen: early typed candidates without a forced primitive

Round thirteen released primitives quickly but sometimes spent a depth slot or
the remaining allowance on an unhelpful prefix move. Keep its negative result
and the legacy default. This intervention expands the early set so useful typed
moves can compete before canonical denominator conversion.

## Implementation and invariants

Native 0.3.5 adds opt-in `proposal_schedule="typed"` to isolated audit-lazy B2
and policy search. The previous `staged` mode remains available as a control.
The cheap batch includes primitives, numerator/denominator wrappers, supported
Horner actions and collect actions with a structural polynomial proof. The
proof permits coefficients rational in other symbols. It does not factor,
expand or canonically convert a rational function.

An expression polynomial in a variable has a reduced denominator independent
of that variable. This sufficient condition releases collect safely. A failed
structural proof leaves collect for the exact deferred catalogue: for example,
`(x^2-1)/(x-1)` becomes polynomial only after cancellation. Partial fractions
and subset proposals also remain deferred. Higher-degree polynomials still
receive collect when they exceed the separate Horner degree limit.

Cheap and deferred batches partition the same configured catalogue, including
action IDs and typed arguments. One attempted cheap action unlocks deferred
enumeration; it can now be collect or Horner as the first depth-one move.
Unknown/deferred choices remain available later. This still changes scheduling
and can delay apart or merge actions; it does not promise the legacy first move
or a global speedup. Prefix interruption is conservatively recorded as unfinished
enumeration, including interruption before a continuation can be queued.

No action semantics, context/domain checks, selected model, features, wall-time
allowances or public defaults change. Successful candidates use the same exact
checks and independent endpoint admission. No operation timeout control is
introduced in this round; that remains a separate experiment.

## Targeted gate before widening

Configuration: [performance_round14.json](../configs/performance_round14.json).
This is deliberately outcome-selected TRAIN diagnosis, not a new benchmark.
Sixteen roots cover the four startup stalls, changed policy endpoints and harmed
deterministic routes from round thirteen. All are from the existing owned TRAIN
cohort. The frozen test set and notebook-derived expressions remain untouched.

First require native catalogue partition tests and replay saved legacy paths.
Then compare B2 and frozen policy under legacy, primitive staging and typed
staging: six arms, 0.1/1 seconds, one randomized block, **192 untraced requests**.
Keep four-root bounded tracing separate (**48 diagnostic requests**). Maintain
the same state/action/depth/candidate/subset bounds and period-four policy
baseline reserve. All returned paths must replay.

Do not widen to the 64-root screen unless **both B2 and policy** have positive
mean root-normalized gain over primitive staging at each budget and **zero lost
legacy endpoints** at either budget in this targeted screen. This strict local
screen is an engineering gate; passing cannot establish neural generalization
or promote a default. If it fails, identify the remaining delayed or expensive
action before another broad timing run or model fit.

## Evidence before timing

Native tests pass **3,913 assertions in two new cases**. They cover rational
coefficients, cancellation-only eligibility, degree limits, cache eviction,
disjoint full-catalogue unions and first-action typed execution. Six Python
interface/process tests pass.

The real TRAIN catalogue gate passes for all 16 roots. Cheap/deferred action IDs
are disjoint and their union matches full enumeration. All **64 saved legacy
selected paths replay**. The gate records where their first moves are cheap or
still deferred. Several successful apart-first paths remain deferred, a concrete
risk to check in the timed screen. Gate timings include Python conversion and
action-identity work and are not native latency or performance measurements.

## Matched screen result

Receipt: [round14_typed_proposals.json](../reports/round14_typed_proposals.json).
Implementation checkpoint: `4ab0278`. All 192 untraced and 48 diagnostic returned
paths replayed. The targeted slice covers 16 roots / 10 ancestry components.

| Typed versus comparator | Budget | Wins / ties / losses | Mean root-normalized gain |
|---|---:|---:|---:|
| B2 versus legacy B2 | 0.1 s | 0 / 12 / 4 | −3.78% |
| B2 versus legacy B2 | 1 s | 2 / 14 / 0 | +4.77% |
| B2 versus primitive staging | 0.1 s | 2 / 11 / 3 | +0.42% |
| B2 versus primitive staging | 1 s | 3 / 12 / 1 | +4.69% |
| Policy versus legacy policy | 0.1 s | 3 / 10 / 3 | +0.75% |
| Policy versus legacy policy | 1 s | 2 / 13 / 1 | +0.41% |
| Policy versus primitive staging | 0.1 s | 2 / 11 / 3 | −0.06% |
| Policy versus primitive staging | 1 s | 4 / 12 / 0 | +0.57% |

The predeclared engineering gate **fails**: some legacy endpoints are lost, and
short-budget policy mean gain over primitive staging is negative. Do not widen
to 64 roots or promote typed staging. Keep legacy scheduling and the selected
round-seven model. These outcome-selected TRAIN results cannot establish a
population improvement or neural benefit.

In the four-root trace diagnostic, typed policy first attempts start in roughly
1.8–4.2 ms. On the three previously stalled roots, guidance actually runs but
still chooses factoring first, exhausting the short allowance. This separates
the now-addressed availability problem from the remaining execution choice.
One-second typed B2 does find a useful new large-input route below.

One short legacy policy request has no worker observation and returns identity.
Three endpoint admissions exhaust time and return identity (typed B2 once,
primitive policy once and typed policy once). No equality disagreement or
controller fallback is reported. Maximum observed supervisor overrun is 1.92 ms.

## Repeated wins and losses

Rather than widening, freeze a separate **post-hoc TRAIN repeatability** check:
[proposal_confirmation_round14.json](../configs/proposal_confirmation_round14.json).
Select two observed wins and two substantial regressions. Compare legacy/typed
B2 and policy, both budgets, three randomized blocks: **96 requests**, all returned
paths replayed. Blocks measure repeatability on these four selected roots; they
are not independent mechanisms or confirmation data. All worker observations
are available and no supervisor overrun is observed in these repeats.

| Case / arm / budget | Legacy endpoints across repeats | Typed endpoints | Finding |
|---|---:|---:|---|
| `004f328776fb`, policy, 0.1 s; input 341 | 167, 167, 163 | 119, 119, 119 | Stable gain |
| Same case, policy, 1 s | 108, 108, 108 | 106, 106, 106 | Stable small gain |
| `172ecf188aa5`, B2, 1 s; input 2,957 | 2,957, 2,957, 2,957 | 713, 713, 713 | Stable deterministic gain |
| `00e5d1132aa7`, B2, 0.1 s; input 209 | 79, 79, 79 | 166, 166, 166 | Stable regression |
| `1096f8faa2ac`, policy, 0.1 s; input 305 | 212, 212, 212 | 214, 214, 214 | Small stable regression |

The initial 305-leaf typed endpoint of 247 did not repeat; keep it in the main
screen rather than replacing it with the better repeats. At one second both
schedules reach 165 on that case and 63 on the 209-leaf case. This reinforces
budget dependence. On the large deterministic win, legacy policy already reaches
696–701 while typed policy reaches 701; it is a B2 improvement, not a new neural
advantage. Three short typed-B2 admissions on that large case exhaust verification
time and return identity safely.

Raw repeat report: `local/round14-typed-repeatability-v1/report.json`, SHA-256
`9cce48edc3fda71437244059ed31b68b290f586bb665b7d6f35e1c7b6a5b4202`.
The report pins config, runtime, policy and script identities plus all compressed
observations. Primary artifacts remain in `local/round14-typed-screen-v1` and
`local/round14-typed-diagnostic-v1`; the catalogue gate is
`local/round14-typed-gate-v1.json`.

A separate four-request trace probe on the 209/341-leaf B2 cases
(`local/round14-failure-trace-v1`) also replays, but bounded logging omits event
tails and changes the final endpoints. It shows proposal resumptions and changed
merge/den selection order; it cannot identify the precise cause of a missing
late improvement. Do not turn that censored tail into a bad-action label.

## Qualification and next patch

Qualification passes **93 ON / 74 OFF C++ tests**, **672 ON module tests**, and
**549 OFF with 123 optional skips**. ASan/UBSan and TSan each pass **5,420 assertions
in 19 native cases**. Nine default B2 fixed-work traces remain identical; native
tests link FLINT without Python/nanobind/MLX. Fresh wheels and the moving parent
remain outside this qualification.

The next patch should retain the useful typed prefix while addressing two
separate costs:

1. Reuse target selection, structural polynomial proofs and action-identity work
   across a state's two batches. The current implementation repeats them and
   can score twice. Measure this overhead on the repeatable 209/341-leaf losses
   with fixed action budgets before another timed comparison. Preserve exact
   catalogue coverage and owning handles under cache eviction.
2. Add an explicit research-only per-attempt deadline beneath the original
   shared allowance. The kernel's nested deadline scopes can only shorten an
   allowance; a single FLINT call remains cooperative and may overrun. Resource
   exhaustion must not become a cached impossibility. Test the three factor
   stalls before a broader slice. Also measure time spent in deferred catalogue
   conversion: merely timing out factor can leave expensive proposal work as the
   next bottleneck.
3. Only then gather budget-specific checked relative preferences and test
   component-disjoint inner-TRAIN transfer. The current arithmetic features do
   not encode remaining time or horizon; its frozen floor-cost head also does
   not distinguish affordable from unaffordable moves. Evaluate this contract
   explicitly before changing feature dimensions or fitting another global
   scheduler. No larger encoder is justified by the current evidence.

The repeated improvements are useful local mechanisms, while the failed gate
still prevents a default change. Keep both facts in the next decision.
