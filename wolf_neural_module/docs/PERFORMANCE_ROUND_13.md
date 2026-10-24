# Round thirteen: release proposals before expensive eligibility work

Round twelve found complete traces in which large TRAIN roots used the entire
0.1-second allowance before generating any operation. Its capacity probe passed;
the next intervention addresses orchestration before changing network geometry.

## Intervention and scope

Native runtime 0.3.4 adds explicit `Session.proposal_schedule("staged")` and the
matching isolated-solver option. It requires `audit-lazy` B2 or neural search.
The default remains `legacy`. No weights, features, transforms, exact checks,
domain conditions or public simplify defaults change.

For each selected state, generate factor, cancel, together, expand and content
actions over the same deterministically selected targets. This prefix does no
polynomial eligibility algebra, subset grouping or proposal-cache writes. After
one actual attempted operation, resume full enumeration, removing the prefix
actions from its result. An exhausted prefix also releases the continuation, so
cached identities cannot stall enumeration. Continuations do not consume another
expanded-state slot. Bounds, protected baseline queues and deadline accounting
remain active. Unfinished continuations make enumeration incomplete.

The stages partition the existing configured catalogue, including variable,
subset and wrapper arguments. Resource failures retain their ordinary statuses.
No finite optimum claim follows from an interrupted or truncated catalogue.
The prefix is cheap to **generate**; its transformations can still be expensive.
Target selection, action identity and optional guidance still consume time.
Scoring two batches can also add overhead and force a primitive before a better
typed action. These are measured risks, not assumed improvements.

## Predeclared diagnostic and matched screen

Configuration: [performance_round13.json](../configs/performance_round13.json).
Runner: [proposal_pilot.py](../scripts/proposal_pilot.py).

Reuse the same 64 owned TRAIN roots and seed-zero frozen round-seven checkpoint
as round twelve. There is no new data generation or model fit. Compare B2 and
policy, each with legacy and staged proposals, in randomized interleaved order
at 0.1 and 1 second. All four arms use the same new binary and resource bounds;
this isolates the opt-in schedule from a binary-version comparison. Policy arms
retain period-four protected baseline ordering. Every returned selected path
must replay; startup/loading stay separate from resident timing.

First trace the four previously diagnosed large roots in a separate diagnostic
run. Then run all 64 roots without tracing (512 requests). Report large inputs
and the cases where the previous TRAIN policy beat B2 separately. Diagnostics
are censored when worker/log tails are missing. Do not infer no proposals from
an unavailable worker observation.

Catalogue parity, replay, default fixed-work trace stability, ON/OFF builds,
native sanitizers and module tests are required. Timing gates inspect both
budgets and preserved successes. A single reused TRAIN block cannot establish
generalization or promote a runtime default or model.

## Evidence

Receipt: [round13_proposals.json](../reports/round13_proposals.json).
Implementation checkpoint: `7ee612e`. Raw runs are local:

- `local/round13-proposal-diagnostic-v1`: 32 traced requests.
- `local/round13-proposal-pilot-v2`: 512 untraced requests.
- `local/round13-qualification-v1`: build, sanitizer and regression evidence.

All 544 returned selected paths replayed. One untraced legacy policy request
has no worker observation; it returned the checked identity fallback. The
maximum observed supervisor overrun is 1.77 ms. One staged-policy short request
exhausted endpoint verification time and safely returned identity. This is a
resource-limit failure, not an equality disagreement. No controller fallback was
reported. A first untraced runner attempt stopped before saving an observation
because the absent trace is represented by `None`; the fixed runner used a fresh
directory. Diagnostic runs and historical observations were preserved.

On the four diagnosed large roots, staged first attempts start in 1.3–3.1 ms.
Three legacy short-budget traces produce no proposals; the fourth first attempts
at approximately 59 ms. The three stalled roots still return their inputs at
0.1 seconds: early whole-target factoring spends the remaining allowance.
All four one-second policy endpoints match their legacy diagnostic controls.
Earlier decisions are real; a short-budget quality improvement is unestablished.

The untraced matched comparison counts lower final LeafCount as a win:

| Staged versus the same legacy arm | Budget | Wins / ties / losses | Mean root-normalized gain |
|---|---:|---:|---:|
| B2 | 0.1 s | 1 / 57 / 6 | −1.72% |
| B2 | 1 s | 1 / 61 / 2 | −0.32% |
| Policy | 0.1 s | 3 / 58 / 3 | +0.21% |
| Policy | 1 s | 1 / 60 / 3 | +0.04% |

Both policy ancestry-clustered intervals include zero. B2's short-budget interval
is negative. Among 15 inputs above 1,000 leaves, policy staging gives 0 / 15 / 0
at 0.1 seconds and 0 / 14 / 1 at one second. On saved round-twelve policy wins,
staged versus legacy gives 0 / 18 / 1 and 0 / 9 / 2 respectively. The preserved
success gate therefore does not pass. These are reused TRAIN diagnostics from
one block and one policy seed, not confirmation intervals.

The staged policy beats staged B2 on 19 / 34 / 11 short-budget cases, but that
comparison uses a weakened deterministic control. It cannot establish a new
neural benefit. Keep **legacy as the default and selected research reference**;
retain staging explicitly opt-in for subsequent mechanism experiments.

Qualification passes: 91 ON / 74 OFF C++ tests; ASan/UBSan and TSan each pass
1,507 assertions in 17 native cases; 669 ON module tests and 549 OFF tests with
120 optional skips. Nine default fixed-work B2 traces remain identical. Native
tests retain dynamic FLINT linkage without Python, nanobind or MLX. No fresh
wheels or moving-parent qualification are claimed.

## What this changes about the next intervention

1. **Avoid requiring a primitive transformation to unlock typed candidates.**
   A 341-leaf example gets an extra initial cancel in staged B2, then reaches
   143 versus legacy 119 at 0.1 seconds and 108 versus 106 at one second. Its
   selected eight-action branch spends a depth slot on that prefix move. A
   129-leaf policy case improves 84→77 at 0.1 seconds but worsens 69→73 at one
   second. Faster startup must preserve useful typed alternatives and depth.
2. **Measure and remove algebra from proposal eligibility.** `denominator_of`
   calls kernel `denominator`, which calls `fraction` and canonical rational
   conversion. Enumeration performs this for terms and targets before emitting
   collect/apart candidates. Horner degree checks, by contrast, already use a
   structural DAG pass. The next cheap stage should include provably eligible
   Horner/collect actions and unconditional wrappers, with exact ambiguous
   denominator work deferred. Require full-catalogue ID parity before timing;
   do not replace exact mathematical predicates with an unchecked heuristic.
3. **Protect the remaining time from individual expensive attempts.** Test
   explicit per-attempt deadlines under the original shared allowance. Keep
   resource exhaustion distinct from mathematical impossibility and do not
   cache it as a negative result. Start with the three known factor stalls and
   saved successful typed routes. An execution cap is another opt-in control,
   not a reason to increase the allowance after an overrun.
4. **Collect fresh relative preferences only where there is usable headroom.**
   Teach checked alternatives that beat the current policy within the declared
   horizon and budget. Keep the passed small feature-capacity result; no larger
   encoder or global scheduler fit is justified by this screen. Component-
   disjoint inner-TRAIN transfer follows only after target decisions improve.

Do not repeat the broad historical held grid or scale training to compensate for
a failed local gate. First recover the harmed TRAIN routes and demonstrate a
final-cost gain at both budgets on a predeclared narrow screen.
