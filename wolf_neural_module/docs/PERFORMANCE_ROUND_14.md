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

Build qualification and timed results are recorded after completion.
