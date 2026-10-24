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

Initial native catalogue/scheduling checks: 1,032 assertions in two cases.
Python interface, option validation and isolated checked-admission tests: three
passed. Full qualification and measured results are recorded when complete.
