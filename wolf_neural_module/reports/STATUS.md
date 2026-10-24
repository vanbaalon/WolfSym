# Neural simplifier status — 24 October 2026

**No model has demonstrated a neural search advantage or been promoted.**
NS-2 v2.1 remains the governing specification. Frozen tests remain closed;
previously trained authored inputs cannot be reused as unseen evaluation data.

The [current decision record](latest/round2.json) consolidates round-two evidence.
Detailed expression-bearing observations stay local; decisions are indexed in
[history.jsonl](history.jsonl). Earlier receipts remain historical evidence.

| Current work | Measured result | Decision |
|---|---|---|
| R0 diagnosis | 76 informative panels among 282 TRAIN frames; 8 among 12 reused validation frames | Fit informative TRAIN decisions before scaling |
| R1 fitting | Conditional typed-operation head with near-best credit: 95.3–100% tie-aware fitting accuracy across three seeds, 320 updates each | Training-fit check passes; diagnostic checkpoints refuse deployment; no generalization claim |
| R2 scheduling | Pending actions share the existing native loop; privileged checked paths pass the action-effort check on 6/9 historical TRAIN headroom cases | Guidance can affect exploration; learned scheduler still pending |
| Revised B2 | No-op memoization, size/recency proposals, syntactic denominator groups, separate child caps and hard invocation bounds | Opt-in runtime 0.2.4 research profile; legacy behavior preserved |
| Broader validation | 200 outcome-independent inputs, six template families, three size strata; 2,600 checked observations. Wider bounded B4 improves on revised B2 on 108 cases | Headroom exists, but revised B2 versus legacy at 0.1 s / 64 attempts gives 0 wins, 197 ties, 3 losses; no baseline promotion |
| Mathematica diagnostic | Cache-cold Wolfbook, 200 validation inputs, 0.1 s: FullSimplify completes 50; B2 loses quality on 47, ties 2, wins 1; 150 unresolved timeouts | Scalar saturation is not established; full pivot budget grid remains open |
| Verification | 480 module tests ON; 413 / 67 optional skips OFF; native 184 assertions / nine cases under ASan/UBSan and TSan | Fixed parent `04c1f1d`: 726 passing / one skip ON. ASan leak detection disabled; current moving-parent integration is separate |

The Mathematica observation is an engineering comparison: a private live kernel
clears caches before each call; it is not process-cold. Reference checking is
outside its operation allowance, while native endpoint checking is inside the
native allowance. No equal-total-time speedup or broad generalization is claimed.
The full scalar pivot decision remains open.

Next work, in order:

1. Attribute the completed FullSimplify quality losses and the three revised-B2
   regressions to missing proposals, resource limits or verification fallback.
2. Extend the cold-cache budget grid and resolve domain implication,
   intermediate-guard retention and content-sign parity concerns.
3. Build verified reversible/horizon pilots, then connect the conditional head
   to native pending search with NumPy/native parity checks. Train cost/value
   heads and measure held-family search outcomes before scaling.
4. Complete the parent search contracts and shared corpus protocol. Retain
   exact/canonical and ancestry protections when adding structural splits.

R3 generation, R4 learned scheduling and R5 controlled evaluation are unfinished.
The [campaign plan](../docs/SIMPLIFIER_TRAINING_SPRINT.md) retains the full NS-2
soundness, review, scale and benefit gates. Antiderivatives remain deferred.

Existing data and controls remain available: [larger garden](larger_garden_checkpoint.json),
[strong teachers](strong_teacher_checkpoint.json),
[authored multi-step admission](multistep_training_admission.json),
[computation-seed admission](search_seed_training_admission.json),
[textbook controls](textbook_practice_pilot.json), and
[search convergence contracts](search_integration_contract.json).
The active benchmark is `local/benchmark-coverage-v2-r2`; its 500 frozen test
inputs have not been opened in this work. External extracted research expressions
remain evaluation-only. Earlier corpus/model details remain in their receipts,
[archived status](archive/STATUS_2026-10-23_baseline.md) and Git history.
