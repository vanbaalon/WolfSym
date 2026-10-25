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

## Qualification

Implementation commit: `c9ecd7a`. Native ON/OFF qualification passes **97 / 74
C++ tests** and **679 ON module tests / 551 OFF with 128 optional skips**.
ASan/UBSan and TSan each pass **5,493 assertions in 23 native cases**. Nine
default fixed-work B2 traces remain identical. Native tests retain dynamic FLINT
linkage without Python, nanobind or MLX. The qualification uses the frozen parent
and recorded adapter; no moving-parent qualification or fresh wheels are claimed.
Source identity and logs: `local/round16-qualification-v1`.

## Matched results

Receipt: [round16_attempt_limits.json](../reports/round16_attempt_limits.json).
Raw primary runs: `local/round16-attempt-screen-v1` and
`local/round16-attempt-diagnostic-v1`. All **240 returned paths replayed**:
192 untraced requests plus 48 separate diagnostic requests. Each comparison below
has 16 paired roots in ten ancestry components, one block and one checkpoint seed.

| Comparison | Budget | Wins / ties / losses | Mean root-normalized gain |
|---|---:|---:|---:|
| Capped B2 versus B2 | 0.1 s | 0 / 14 / 2 | −3.23% |
| Capped B2 versus B2 | 1 s | 1 / 13 / 2 | −5.97% |
| Capped neural versus neural | 0.1 s | 0 / 16 / 0 | 0% |
| Capped neural versus neural | 1 s | 0 / 13 / 3 | −10.37% |
| Capped hybrid versus ordinary hybrid | 0.1 s | 0 / 14 / 2 | −1.10% |
| Capped hybrid versus ordinary hybrid | 1 s | 1 / 13 / 2 | −6.28% |
| Capped hybrid versus capped B2 | 0.1 s | 2 / 13 / 1 | −0.23% |
| Capped hybrid versus capped B2 | 1 s | 0 / 14 / 2 | −0.31% |
| Capped hybrid versus capped neural | 0.1 s | 7 / 7 / 2 | −2.31% |
| Capped hybrid versus capped neural | 1 s | 3 / 11 / 2 | −0.24% |

**The predeclared engineering gate fails.** Capped hybrid also loses three
uncapped B2 endpoints at 0.1 seconds and two at one second. Keep both controls
opt-in, the selected round-seven weights unchanged and the legacy default.
Do not widen to validation or frozen tests after this rejection.

Timeout activation works: capped hybrid activates on 8/16 short and 15/16 long
requests, including two timeout-triggered takeovers at each budget. Ordinary
hybrid activates on 6/16 and 13/16 respectively. All hybrid and B2 workers finish;
one short observation is unavailable in each neural-from-start arm, returning
identity. These remain in the comparison. No endpoint-check failures, equality
disagreements or controller fallbacks are reported. Maximum supervisor overrun
is 1.80 ms across arms and zero in both hybrids. Cooperative attempt overruns
reach **48.20 ms in capped hybrid** and **82.97 ms across all capped arms**;
individual FLINT calls remain non-interruptible.

The 2,957-leaf case repeats the intended recovery in both the primary and traced
runs: B2 and ordinary hybrid return 2,957; capped B2 reaches **1,928**, capped
hybrid **2,073**. However, uncapped neural reaches **701**, versus 2,073 when
capped. The hybrid trace shows the initial `apart` timing out, then handoff;
subsequent `factor` candidates also hit the cap during exact checking. At 0.1 s,
all six arms exhaust proposal work before attempting an action on this input.
An attempt cap cannot repair that startup cost.

Two losses outweigh the recovery. On `0604884eddd6` (6,695 leaves), uncapped B2
and ordinary hybrid reach **972**, while capped versions retain **6,695**. On
`2fd9b624d33c` (1,859 leaves), B2 and ordinary hybrid reach **151**, while their
capped variants reach **985 / 987**. More attempted actions do not compensate for
discarding valuable continuations. These observations motivate a separate
post-hoc trace diagnosis, not tuning the 50 ms threshold on these inputs.

## Failure diagnosis and next intervention

The additional **24 post-hoc traced requests** are recorded separately in
[round16_attempt_failure_diagnosis.json](../reports/round16_attempt_failure_diagnosis.json),
with raw artifacts in `local/round16-loss-diagnostic-v1`. They also replay, for
**264 returned paths across the round**. Their outcome-selected inputs and
diagnostic timing cannot be used to change the primary gate decision.

Six matched action identities at one second connect a censored capped action
to an uncapped checked child on the selected successful path. On the 1,859-leaf
input, all three capped variants lose a `factor` action that succeeds uncapped
in **93–95 ms**, including its check. A non-interruptible call already consumes
about 91–92 ms in the capped run before the candidate is rejected. On the
6,695-leaf input, B2 and hybrid lose a `num` action that succeeds in **139–140 ms**;
neural-from-start loses a `factor` action that succeeds in **135 ms**, including
about 68 ms of local exact checking. This supports a specific lost-work mechanism,
not a need for a larger encoder. Some traces truncate; observed operation counts
and identity matches are lower bounds, and absent events are not failures.

Stage the next implementation around **bounded deferral and retry**, before any
new blanket cap or model fit:

1. Preserve timed-out action tickets with owning expressions, structural action
   identity, context, domain conditions and original root depth. Retain successful
   immutable outputs for later checking. No unchecked child enters the frontier.
2. Give selected deferred work one larger retry from the original remaining
   allowance, after other candidates have had an opportunity. Count the retry as
   an attempted action. Keep a bounded queue and report preparation versus check
   timeouts separately. A retry is another attempt, not resumed FLINT execution.
3. First establish a fixed-work replay test for both lost routes and the rescued
   2,957-leaf case. Then freeze retry allocation before a matched screen with
   uncapped, capped and deferred B2 controls as well as neural variants. Require
   recovery of these routes without sacrificing their uncapped endpoints before
   widening; do not silently grant extra global time, actions or depth.
4. Reuse proposal eligibility work across batches next. The zero-action startup
   case remains outside the attempt mechanism. Preserve the configured action
   union and default fixed-work traces while measuring enumeration separately.
5. Only after useful alternatives are reachable within the budget, collect fresh
   relative action preferences and fit budget-aware guidance. Keep censored
   timeouts masked. More short labels or another global score change will not
   recover actions the runtime has discarded.

These are subsequent tasks. This round implements and qualifies attempt limits
and timeout-triggered handoff, then rejects their uniform-cap configuration.
