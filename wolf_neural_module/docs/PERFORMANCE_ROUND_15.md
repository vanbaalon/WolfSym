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

## Results and decision

Receipt: [round15_handoff.json](../reports/round15_handoff.json). Implementation
commits: `004cea8`, `3964606`. Raw runs are
`local/round15-handoff-screen-v1` and `local/round15-handoff-diagnostic-v1`.
All **288 returned paths replayed**. The 256 primary requests use two blocks on
16 roots, so each budget has 32 paired observations, not 32 independent inputs.

| Comparison | Budget | Wins / ties / losses | Mean root-normalized gain |
|---|---:|---:|---:|
| Handoff versus B2 | 0.1 s | 6 / 23 / 3 | +2.55% |
| Handoff versus B2 | 1 s | 1 / 31 / 0 | +0.01% |
| Handoff versus neural-from-start | 0.1 s | 13 / 15 / 4 | +0.87% |
| Handoff versus neural-from-start | 1 s | 8 / 16 / 8 | −4.32% |
| Non-triggering control versus B2 | 0.1 s | 3 / 29 / 0 | +0.29% |
| Non-triggering control versus B2 | 1 s | 0 / 32 / 0 | 0% |

The handoff activates in **12/32 short** and **26/32 one-second** requests. Mean
observed takeover times are about 45 ms and 113 ms of native search respectively.
No takeover scores more than 256 queued candidates. The waiting control makes
zero model calls in all 64 requests. Its three short-budget wins illustrate
timing variability despite equal fixed-action ordering; do not attribute those
differences to learning.

On the 209-leaf input, handoff reaches **78 versus B2's 166 in both blocks**. This
case supplies much of the mean short-budget gain. Conversely, on the 2,957-leaf
input at one second, a long initial deterministic operation prevents takeover:
handoff returns 2,957 while neural-from-start reaches 701 in both blocks. On the
341-leaf input, handoff loses to B2 in both short blocks (152/143 versus 143/119).
These are useful mechanisms, not an overall benefit claim.

The predeclared gate **fails**: three short B2 endpoints are lost, and mean
one-second quality is worse than neural-from-start. Handoff remains **opt-in**;
the default scheduler and selected checkpoint stay unchanged. No larger or frozen
evaluation follows. Two short neural-from-start workers return no observation
and use identity; retain them in the table and avoid treating that comparison as
pure ordering evidence. All handoff and waiting-control workers complete. No
endpoint failures, equality disagreements or controller fallbacks are reported
in the primary run. Maximum observed supervisor overrun is 2.24 ms, in the
neural-from-start arm; none is observed in the hybrid arm.

Final qualification: **95 ON / 74 OFF C++ tests**, **676 ON module tests**, and
**550 OFF with 126 optional skips**. ASan/UBSan and TSan each pass **5,473 assertions
in 21 native cases**. Nine default fixed-work B2 traces are unchanged. Native
tests link dynamic FLINT without Python, nanobind or MLX. No new wheels or
moving-parent qualification is claimed.

Next: add an explicitly bounded individual-attempt control and measure whether
the hybrid can take over after a costly failed attempt. Keep timeout records
distinct from mathematical impossibility, preserve all original budgets and
report cooperative FLINT overruns. Proposal-work reuse and budget-specific
relative supervision remain subsequent tasks.
