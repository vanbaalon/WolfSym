# Simplifier entry-point behavior

Checked against the round-seven implementation, 24 October 2026. This records
current behavior, not a new compatibility promise or a default change. NS-2 v2.1
continues to govern promotion and domain expansion.

| Entry point | Execution and goals | Checking, budget and fallback |
|---|---|---|
| Public `simplify`, B0/B1/B2/B3/B4 | `auto` chooses available compatible native search; `python` selects the reference; explicit unavailable `native` fails. `Goal` supports the documented measures and common-denominator hard form | Catalogue defaults to v1. Exact operations, independent endpoints and replay retain separate statuses. Native-call overruns are reported; bounded graph exploration does not imply global optimality |
| Public `simplify`, arithmetic controller | Explicit `strategy="neural"` plus compatible checkpoint; Python and native controller paths; learned guidance requires default leaf-count goal and the checkpoint's catalogue | Invalid checkpoint/goal/catalogue or non-finite guidance disables guidance and uses deterministic search within the remaining original allowance. V3 selects the lazy research profile; reserve four is a separate opt-in isolated/session setting |
| Older graph-model search | Separate Python research path, leaf-count goal and matching catalogue | Native graph-model inference is unavailable. Invalid/incompatible checkpoints fall back to Python B2; this is not the evaluated v3 conditional controller |
| Direct `search.native.search` | Native session; selected strategy/measure/hard form; `engine="parent"` supports deterministic B2 only | Prepares an identity fallback, reserves time for independent checking, admits progressive independently checked incumbents for default-form goals. Required-form results use the final form/check path; progressive hard-form admission is unavailable |
| Isolated `DeadlineSolver.solve` | Current API is leaf count with no required form; explicit checkpoint enables arithmetic guidance, otherwise deterministic B2 | Public allowance includes startup, IPC and checking. Supervisor admits snapshots received before deadline; a retired worker is replaced, and overrun is reported. The process boundary does not make the solver hard real-time |
| `DeadlineSolver.solve_resident` | Same solver/goals, explicit resident measurement regime | Prewarms before **each** measured request, including after replacement; records loading/prewarm separately. This is distinct from public cold-start latency |
| `DeadlineSolver(..., reuse_admission=True)` | Opt-in round-seven process-local checked-record callback | Wrapper performs the independent check once. Record is bound to source/context, guards, goal, resource contract, checker evidence, payload and expiry. Unissued/corrupted records fail; this is not a caller-provided verification flag. Default remains the historical repeated-check path |
| Parent strategy adapter | Qualified deterministic B2 bridge on the pinned parent snapshot | Learned pending-frontier orchestration is not consolidated into the parent. Current moving-parent and fresh wheel qualification remain separate release gates |

V3 checks exact rational domain implication and retains intermediate guards.
Older catalogues have their own versioned behavior; do not infer the v3 contract
from an omitted/default catalogue argument. No downstream entry point can
recover construction restrictions already erased before receiving the input.
Eligible external captures must carry those restrictions from their source.

`Session.decision_trace(events, bytes, capture_states)` is opt-in native B2-style
search instrumentation (runtime 0.3.2). Bounds apply to native record storage,
including captured binary CBOR; JSON/IPC encoding has its own size limit. Records
use the native steady elapsed clock, while isolated results use supervisor
admission time. Timers can overlap and must not be summed as disjoint work.
Omitted events and incomplete worker traces prevent complete causal attribution.
Captured states acquire training status only through checked TRAIN provenance,
replay, partition reservations and the data admission pipeline.
