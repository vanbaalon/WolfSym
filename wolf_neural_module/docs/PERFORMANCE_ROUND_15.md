# Round fifteen: deterministic search first, neural guidance on a plateau

User-requested addition to the active improvement list: start native deterministic
search, then use the learned controller when checked progress stalls. Implement
this before another proposal-cache or model-fitting experiment, keeping those
tasks on the list.

## Search contract

Native 0.3.6 adds `Session.neural_handoff` and public `simplify(..., handoff=True)`
for explicitly selected v3 native neural search. Defaults are 16 attempted
operations and 20 ms since the last strictly improving exactly checked incumbent,
with at least 10 ms remaining. **Both** plateau conditions must hold. They are
configurable, validated and fixed before evaluation. An improvement resets the
plateau counters. Duplicates, identities and unverified candidates do not reset
them. Loading is accounted separately for resident measurements; the public
`simplify` allowance includes checkpoint loading.

Before the trigger, native B2 ordering is preserved and the model makes no
inference calls. At takeover, re-score at most 256 already pending actions,
grouped by their owning source state, then score future expansions using the
existing controller and amortization rule. Quantization and action-ID tie-breaking
are unchanged. Deterministic exploration retains one slot in four after takeover
in the public API and measured policy arms.

This is a **one-way handoff inside the same native search**. Preserve the best
checked incumbent, frontier, operation caches, visited graph, root-relative depth,
growth bound and state/action counts. Use the original remaining allowance,
including handoff inference and endpoint checks. A non-finite inference restores
deterministic pending priorities and continues within that allowance. A compatible
checkpoint that fails loading keeps the public API's checked B2 fallback.

The controller reorders the same configured transformations; it does not invent
algebraic rules or require a new model. If B2 exhausts the configured graph or a
resource bound, there is no restarted search allowance. Handoff cannot interrupt
an in-flight FLINT operation. Proposal stalls and a single expensive call can
therefore still prevent takeover; bounded attempts remain a separate next task.
Hard forms, other measures, scheduler sidecars and oracle hints are excluded from
this initial handoff contract. Existing non-handoff defaults stay unchanged.

```python
from wolfsymb_neural import Budget, simplify

result = simplify(
    expression, strategy="neural", backend="native", model=checkpoint,
    budget=Budget(seconds=1, catalogue="v3"),
    handoff=True,
)
# Or handoff={"stall_actions": 16, "stall_seconds": 0.02,
#             "min_remaining": 0.01, "reprice": 256}
```

For resident experiments, `DeadlineSolver(checkpoint, profile="audit-lazy",
handoff=True, reserve_every=4)` offers the same handoff with whole-worker deadline
isolation. `handoff_status`, `handoff_actions`, `handoff_seconds`, `handoff_scored`
and `handoff_repriced` report the transition even without tracing. `waiting` means
the trigger was not reached before search stopped; `active` does not itself mean
that neural guidance improved the result. Traces add a bounded `handoff` event.

## Predeclared comparison

Use [performance_round15.json](../configs/performance_round15.json) and the same
16 owned TRAIN roots / 10 ancestry components as round fourteen. This remains an
outcome-selected diagnostic slice. Compare B2, neural from the start, hybrid
handoff, and an installed-model waiting control whose trigger cannot fire.
Keep proposal scheduling legacy in every arm to isolate handoff. Use identical
budgets at 0.1/1 second, two randomized blocks: **256 untraced requests**. Separate
four-root traces use one block (**32 requests**). Every returned path must replay.

Correctness gates: identical fixed-action B2 prefixes before takeover; no inference
in the waiting control; exactly checked progress resets the plateau; bounded
repricing; original action/depth/time accounting; safe non-finite fallback; no
cross-request trigger state; public and isolated API replay. Timing gates require
positive mean gain versus both B2 and neural-from-start at both budgets and no
lost B2 endpoints on the targeted slice before widening. A pass still cannot
promote a default or establish neural benefit on independent inputs.

Initial checks pass: 53 native assertions in two cases and four Python tests.
The final source also preserves B2's snapshot allowance while the installed
model is waiting. Fixed-action prefix checks include 1,024 / 8,192 / 65,536-byte
cache limits. Model cache reservation takes effect on takeover. This refinement
uses a fresh `round15-r2` source/build/qualification; initial source and logs are
retained separately.
Full qualification and measured results follow below.
