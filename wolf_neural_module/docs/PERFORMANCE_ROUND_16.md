# Round sixteen: bounded attempts and timeout-triggered handoff

The hybrid from round fifteen can lose its entire deterministic phase to one
costly operation. Add an opt-in individual-attempt control before another model
fit. Keep the same expressions, actions and total resource allowance.

## Contract

Native 0.3.7 adds `attempt_limits(seconds=0, fraction=0)` to a session and
`attempt_limit={...}` to public B2/neural simplify and isolated solver calls.
Zero disables either component. An attempt receives the smaller of its fixed
cap, the configured fraction of **remaining** native time, and that remaining
time. Preparation, rebuilding, domain proof and local exact checking share the
attempt allowance. Proposal enumeration, neural scoring and independent endpoint
admission keep their existing accounting under the original total allowance.

The kernel uses cooperative nested deadlines, so a single FLINT call can overrun.
Record `attempt_timeouts` and maximum observed `attempt_overrun_seconds`; do not
describe the cap as a hard real-time bound. An unchecked candidate that consumes
the attempt allowance is not admitted. A fully checked result returned late by
a non-interruptible local check can still be retained within the global budget.
No timeout is cached as mathematical impossibility. Successful immutable outputs
may remain cached for later checking. Any timed-out operation prevents a complete
search/optimality claim.

Add `handoff={"on_timeout": True}` as an explicit alternative trigger when attempt
limits are active. One costly timed-out attempt can then activate guidance without
waiting for 16 attempts / 20 ms of ordinary plateau. The minimum remaining-time
guard still applies. Preserve the existing frontier, caches, incumbent and all
global counters. `handoff_reason` distinguishes `plateau` from `attempt_timeout`.

```python
result = simplify(
    expression, strategy="neural", backend="native", model=checkpoint,
    budget=Budget(seconds=1, catalogue="v3"),
    handoff={"on_timeout": True},
    attempt_limit={"seconds": 0.05, "fraction": 0.25},
)
```

The same attempt limit works with native B2, which is an essential control:
better allocation of algebra time must not be mistaken for neural benefit.
Default simplify, model and proposal schedules remain unchanged. B3/B4 and parent
adapter attempts are excluded from this initial control. Capping does not fix
expensive pre-action enumeration; measure that failure separately.

## Frozen screen

Configuration: [performance_round16.json](../configs/performance_round16.json).
Use the same 16 owned TRAIN roots / 10 ancestry components and selected round-seven
seed-zero checkpoint. No new corpus, teacher or model training is involved.

Compare six arms: B2, capped B2, neural-from-start, capped neural-from-start,
ordinary handoff, and capped handoff with timeout activation. Keep proposal
scheduling legacy throughout. The fixed cap is 50 ms, also bounded by one quarter
of remaining time. This preserves room for the previously observed roughly 40 ms
useful factor route at one second while bounding longer stalls. Thresholds are
fixed before this screen and are not tuned per input.

One randomized block at 0.1/1 seconds gives **192 untraced requests**. Separate
four-root tracing gives **48 diagnostic requests**. Require full selected-path
replay and unchanged total-budget accounting. Before widening, capped hybrid
must have positive mean root-normalized gain versus ordinary hybrid, capped B2
and capped policy at both budgets, with no lost uncapped B2 endpoints. This remains
a targeted TRAIN engineering screen, not independent confirmation or promotion.

Initial checks: 20 native assertions in two new cases and seven Python checks
across attempt/handoff APIs. A one-nanosecond test cap deterministically exercises
timeout and retry; it is not a proposed runtime threshold. Timeout activation is
tested before the ordinary plateau threshold, and public/isolated results replay.
