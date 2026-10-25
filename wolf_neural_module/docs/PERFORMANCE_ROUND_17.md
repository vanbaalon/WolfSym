# Round seventeen: simplification as budgeted optimization

The user asks for an effective optimizer, not an increasing number of search
steps. Round sixteen showed why the distinction matters: uniform attempt caps
discarded useful 93–140 ms moves while producing more short attempts.

## Objective and computational decisions

For input `e`, domain `D`, form requirement `F` and allowance `T`, minimize

```
E[C(best independently checked feasible expression found by policy π before T)]
```

over the search policy, with the configured action, state, memory and root-depth
bounds retained. Feasible means equivalent under the stated domain and satisfying
the requested hard form. Keep hard-form attainment separate when no feasible
endpoint is found. The current screen uses LeafCount with no hard form. Path
length consumes a resource; it is not the primary product objective. The NS-2
0.01-per-action supervised target remains the existing training reference;
this round does not silently retrain or change it.

There are two optimization problems: finding an equivalent low-cost expression,
and deciding which computation is worth doing next. The latter state includes
the checked incumbent, frontier, completed work, deferred actions and remaining
resources. Raw expression size and operation identity alone cannot express all
of that context. A future controller should predict improvement over the current
incumbent within the remaining budget, including the probability and cost of
finishing checks. This is a hypothesis for controlled supervision, not a claim
that the current network estimates that quantity.

[Anytime heuristic search](https://arxiv.org/abs/1110.2737) motivates retaining
improving solutions as computation continues; its A* optimality bounds do not
transfer to our non-admissible learned scores. [Selecting Computations](https://proceedings.mlr.press/r10/hay12a.html)
motivates choosing computations by expected decision improvement. [NeuRewriter](https://arxiv.org/abs/1810.00337)
is a direct learned local-rewriting optimization example, with different tasks
and semantics. [egg](https://arxiv.org/abs/2004.03082) motivates sharing equivalent
representations and separating exploration from cost-based extraction. These are
design connections; this patch does not add an e-graph or claim their results
apply to checked rational macros.

Do not prune solely because a current expression is larger than the incumbent:
temporary growth can uncover a much smaller endpoint. A graph joins repeated
states; a tree depiction must not imply that duplicate paths are new evidence.
Stop on the original resource limits, preserve the best admitted result, and
claim an optimum only for a fully explored configured finite graph. More nodes,
lower offline ranking loss and a shorter teacher trace are diagnostic metrics.
Primary decisions use checked endpoint quality under matched total wall time;
checked anytime area and time-to-quality are secondary.

## Implemented intervention

Native **0.3.8** adds `attempt_retries(seconds, fraction, every, max_pending)`.
The public/native/isolated API accepts nested retry settings:

```python
result = simplify(
    expression, backend="native", strategy="neural", model=checkpoint,
    budget=Budget(seconds=1, catalogue="v3"),
    handoff={"on_timeout": True},
    attempt_limit={
        "seconds": 0.05, "fraction": 0.25,
        "retry": {"seconds": 0.2, "fraction": 0.75,
                  "every": 4, "max_pending": 64},
    },
)
```

An attempt timeout creates an owning, request-local ticket with its original
source, target, typed arguments, action identity and source-state index/depth.
After four other attempted actions, a ticket can use one larger attempt. Leave
at least four other attempts between retries; drain eligible work if the normal
frontier is exhausted. Pick the best eligible deferred ticket by its priority
when deferred, then structural action ID. The first implementation does not
re-score deferred tickets during neural handoff; report this limitation.

Retry allowance is the larger of the current initial-attempt allowance and
`min(200 ms, 75% of remaining native time)`, always bounded by remaining total
time. Every retry counts as an action, adds one edge at the original source
depth, and uses unchanged growth/domain/equality checks. It never starts a fresh
search. Preparation and exact checking share that allowance. Endpoint checking
remains under the original public allowance. No unchecked result is admitted.

The separate queue holds at most 64 tickets and evicts the worst if a better
ticket arrives. A structural action can be scheduled for retry at most once per
request. The seen-identity set is bounded by original attempted actions.
Successful immutable operation outputs reuse the existing bounded cache when
available; tickets remain valid after eviction, but an evicted output may need
recomputation. Neither a timeout nor queue eviction is a mathematical rejection.
Cooperative FLINT overruns remain possible. A timed-out search makes no
completeness or optimality claim even if a later retry succeeds.

Record retry admissions, discards, peak queue, actual attempts, checked children
and strict improvements, plus preparation/check timeout counts. Default behavior
and all weights remain unchanged. Retry requires capped `audit-lazy` B2/neural;
a fresh public B2 session selects that profile only when retry is explicit.
Plain limits disable retries when installed on a reused compatible session.

## Gates frozen before measurement

[performance_round17.json](../configs/performance_round17.json) retains the same
16 outcome-selected owned TRAIN roots / ten ancestry components, same selected
round-seven seed-zero model, legacy proposals, and 0.1/1 second budgets. There
is no corpus acquisition, model fit, held validation or frozen-test access.

Before timing, replay three saved round-sixteen routes and test their endpoint
reachability using offline path hints, with original action/depth/state bounds
and a **30-second diagnostic allowance**. These are reachability checks excluding
discovery, not evidence of timed superiority. Initial checks recover all three:
references 972 / 151 / 701 are reached or improved. Save source identities and
fresh traces separately in `local/round17-retry-paths-v1`.

Compare uncapped, capped and retry B2, neural-from-start, and hybrid: nine arms,
one randomized block gives **288 untraced requests**. Four separate traced roots
give **72 diagnostic requests**, including the two cap losses and the stalled
large case. Fix retry at 200 ms / 75% remaining, four intervening attempts,
64 tickets before looking at these timed outcomes.

Before widening, require positive mean retry-hybrid gain over capped hybrid at
both budgets, no lost uncapped B2 endpoints, and no mean loss against uncapped
neural-from-start at either budget. Every returned path must replay. A pass is
only a targeted TRAIN engineering result, not independent neural-benefit evidence.
If the gate fails, do not sweep thresholds on this slice or promote defaults.

Initial tests pass **60 native assertions** and **ten Python checks** across retry,
cap and handoff contracts, including tiny-cache ownership, one-retry limits,
depth/action bounds, public/isolated replay and invalid-model fallback.

Next, use these results to choose between proposal-work reuse and a more targeted
retry decision. Only then collect fresh budget-conditioned relative preferences.
For future learning, undiscounted incumbent-improvement rewards telescope to final
cost reduction; combining them with the same terminal reward would double count.
Any such objective change needs a versioned experiment against the current
NS-2 training reference. Unexecuted and censored alternatives remain masked.
