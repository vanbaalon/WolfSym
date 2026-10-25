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

## Qualification

Implementation commit `dcff363` passes **98 ON / 74 OFF C++ tests**, **682 ON
module tests**, and **552 OFF with 130 optional skips**. ASan/UBSan and TSan each
pass **5,553 assertions in 24 native cases**. Nine default fixed-work B2 traces
remain identical. Native-only tests retain dynamic FLINT linkage without Python,
nanobind or MLX. Source manifest and logs are in `local/round17-qualification-v1`.
No new wheels or moving-parent qualification is claimed.

## Timed results and decision

[round17_deferred_retries.json](../reports/round17_deferred_retries.json) links
the immutable run reports and qualification. Raw runs are
`local/round17-retry-screen-v1` and `local/round17-retry-diagnostic-v1`.
All **363 returned paths replay**: 288 primary, 72 diagnostic, and three saved-route
gate results. Each timed comparison has 16 roots, ten ancestry components, one
block and one checkpoint seed. These remain outcome-selected TRAIN diagnostics.

| Comparison | Budget | Wins / ties / losses | Mean root-normalized gain |
|---|---:|---:|---:|
| Retry B2 versus uncapped B2 | 0.1 s | 0 / 13 / 3 | −3.67% |
| Retry B2 versus uncapped B2 | 1 s | 1 / 14 / 1 | +1.66% |
| Retry B2 versus capped B2 | 1 s | 3 / 13 / 0 | +7.63% |
| Retry neural versus uncapped neural | 0.1 s | 0 / 16 / 0 | 0% |
| Retry neural versus uncapped neural | 1 s | 0 / 14 / 2 | −0.03% |
| Retry neural versus capped neural | 1 s | 3 / 13 / 0 | +10.34% |
| Retry hybrid versus ordinary hybrid | 0.1 s | 0 / 13 / 3 | −3.67% |
| Retry hybrid versus ordinary hybrid | 1 s | 1 / 13 / 2 | −1.92% |
| Retry hybrid versus capped hybrid | 0.1 s | 1 / 15 / 0 | +0.02% |
| Retry hybrid versus capped hybrid | 1 s | 2 / 14 / 0 | +4.36% |
| Retry hybrid versus retry B2 | 1 s | 0 / 13 / 3 | −3.59% |
| Retry hybrid versus uncapped neural | 1 s | 3 / 8 / 5 | −6.24% |

The retry configuration fixes much of the uniform-cap damage at one second.
On the 2,957-leaf case, retry B2 reaches **743**, versus uncapped B2's 2,957 and
capped B2's 1,928. Retry neural recovers **701**, matching uncapped neural, versus
capped neural's 2,073. On the 1,859-leaf case, retry B2 reaches **151**, matching
uncapped B2, versus capped B2's 985. These recoveries also appear in the separate
trace diagnostics, with small endpoint variability on the 1,859-leaf case.

The 6,695-leaf case remains a counterexample: uncapped B2 reaches **972**, retry
B2 **4,203** and capped B2 6,695. Retry hybrid reaches **5,031**, versus ordinary
hybrid's 972. Retry neural reaches 1,741, close to uncapped neural's 1,715.
Recovering the availability of a useful move does not guarantee it is selected
early enough to finish its continuation. The 30-second offline-hint gate reaches
925 / 123 / 679 on the three saved cases, demonstrating reachability under a
different allowance, not contradicting these timed losses.

Checked anytime metrics expose the cost of the extra work. At one second, mean
normalized anytime gain is **+3.33%** for retry B2 versus capped B2 and **+6.25%**
for retry neural versus capped neural. Against uncapped neural, retry neural
loses **1.92% of normalized anytime area** despite nearly matching its endpoint
quality. Retry hybrid versus uncapped neural loses **7.03% of anytime area**.
More eventual progress is not automatically earlier useful progress.

Available primary telemetry records **17 short-budget retries and zero strict
incumbent improvements**, versus **36 one-second retries and eight improvements**
across the three retry arms. One short worker observation is unavailable in each
neural-from-start variant; their identity fallbacks remain in every comparison,
and their missing telemetry is not evidence of failed actions. All B2 and hybrid
workers complete. Queue peaks reach seven, below the bound of 64, with no retry
evictions, so queue capacity is not binding. Model parameters are fixed across
the controls; the observed recoveries come from runtime allocation changes.
The tiny short-budget endpoint gain over capped hybrid is not a checked retry
improvement and may reflect timing variation.
No endpoint-check failures, equality disagreements or controller fallbacks are
reported. Maximum supervisor overrun is 2.02 ms in uncapped neural and zero in
hybrids; maximum cooperative attempt overrun is 89.06 ms across capped/retry arms.

**The predeclared gate fails.** Positive hybrid gain over capped hybrid occurs
at both budgets, but three short and two long uncapped B2 endpoints are lost,
and hybrid loses mean quality against uncapped neural at both budgets. The
one-second retry-B2 versus uncapped-B2 ancestry interval also includes zero.
Keep the selected weights, uncapped defaults and legacy proposal schedule;
all caps, retry and handoff options remain experimental and opt-in. No threshold
sweep, wider validation or frozen evaluation follows this result.

## What the optimization framing changes next

1. **Reduce repeated proposal work before allocating more search time.** Reuse
   target ordering and eligibility across incremental batches, while proving
   action-union parity and unchanged default fixed-work traces. Measure startup
   time and checked quality; proposal speed alone is not acceptance evidence.
2. **Rank computations relative to the incumbent and remaining allowance.** The
   same move can be productive at one second and useless at 0.1 seconds. The
   deferred queue currently keeps stale priorities from before handoff. A future
   bounded repricing intervention must compare deterministic retry, current
   retry hybrid and neural-from-start under the same total allowance. Do not
   hard-code the three known cases or infer an operation-wide blacklist.
3. **Fit only after measured reachable headroom.** Collect fresh TRAIN decisions
   where alternative schedules differ under the deployment budget, with current
   incumbent, remaining time, completed/check status and action correspondence.
   Start with a small relative decision model and an oracle ordering test on
   unseen TRAIN components. Preserve unknown/censored masks and the selected
   reference until checked timed quality improves.

The useful change from this round is a working, tested mechanism for returning
to expensive opportunities, with measured local recoveries. It is not a promoted
effective strategy for all simplification inputs. The remaining failure is
choosing what computation to finish, and when.
