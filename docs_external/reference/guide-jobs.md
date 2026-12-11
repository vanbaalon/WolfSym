# Jobs, handles and derivation checks

A long computation runs as a **job**: `jobs.submit(script, budget=...)` returns `job:N` at once and a detached
worker process runs the script statement by statement, so the job outlives the connection, the agent and the shell.
`status`, `events` (plan, progress, checkpoints, alerts, completion; `seq` strictly increasing), `peek` (values so
far with handles, the running statement, kernel progress), `pause`, `resume`, `cancel`, `extend_budget` and
`result` work from any process. States: queued → running ⇄ paused → succeeded | failed | cancelled |
budget_exhausted.

Budgets: a statement that runs into the time or memory budget is stopped at the kernel's next cooperative check;
`on_budget="pause"` waits for `extend_budget` and `resume` (the statement runs again), `"fail"` ends with the
completed statements as a partial result. Alerts are never suppressed: budget_80, projected_overrun, stall,
memory_pressure, budget_exhausted, checkpoint_failed. Checkpoints (after the first statement, after any of 1 s or more, before
a pause, at the end, and otherwise while they cost at most 5% of the time) let `resume` continue a job whose worker
died, with the same values. `estimate` predicts times as ranges, calibrated from earlier runs.

Handles: each Expr a job produces is stored under `ex:<digest>` (SHA-256 of its normal form); `describe_handle`,
`terms_handle`, `compare_handles` and `value_of` read it back without re-evaluating text.

Guardrails: `check_steps` verifies a derivation one equality at a time (True only certified, False only with an
exact witness) and names the hidden assumption of a failing step; `lint` finds likely mistakes in a script before
it runs; `handoff` summarises a job for the next agent or a person, or replays it as a script. The MCP tools
`job`, `handle`, `check_steps` and `lint` and the command `wolfsymb job` expose the same functions.

## Jobs

- [`jobs.submit`](jobs.submit.md) — start a job in a detached worker; returns {'job': 'job:N', 'state': 'queued', ...} at once.
- [`jobs.status`](jobs.status.md) — the state: state, done, total, used_seconds, budget, statement, alerts, rss_mb, checkpoint; a job whose worker died is failed with resumable: True.
- [`jobs.events`](jobs.events.md) — the events after seq `since`: plan, progress, state, checkpoint, alert, statement_failed, resumed, done.
- [`jobs.peek`](jobs.peek.md) — the valid partial result now: completed values (summaries, handles), the running statement, kernel progress (op, unit, done, total, partial size).
- [`jobs.pause`](jobs.pause.md) — pause at the next statement or user-function call.
- [`jobs.resume`](jobs.resume.md) — continue a paused job; a job whose worker is gone restarts from its last checkpoint in a new worker.
- [`jobs.cancel`](jobs.cancel.md) — stop at the kernel's next cooperative check; the checkpoint is kept.
- [`jobs.extend_budget`](jobs.extend_budget.md) — add time or memory to the budget without restarting.
- [`jobs.wait`](jobs.wait.md) — wait until the job reaches a final state (or `until`).
- [`jobs.result`](jobs.result.md) — records, values with handles and summary of a finished job, or its partial result.
- [`jobs.list_jobs`](jobs.list_jobs.md) — the jobs, newest first, with state and progress.
- [`jobs.estimate`](jobs.estimate.md) — predicted time per statement and in total as ranges, with a quality (calibrated, rough or unknown) and risk flags.

## Handles

- [`jobs.store_handle`](jobs.store_handle.md) — store an Expr content-addressed; returns 'ex:<sha256>'.
- [`jobs.value_of`](jobs.value_of.md) — the Expr stored under a handle or a unique prefix of 8 or more hex digits.
- [`jobs.describe_handle`](jobs.describe_handle.md) — type, size, terms and a preview of a stored value.
- [`jobs.terms_handle`](jobs.terms_handle.md) — a page of the terms of a stored sum.
- [`jobs.compare_handles`](jobs.compare_handles.md) — terms only in a, only in b, and whether a − b is zero (certified, or with a witness).

## Guardrails

- [`guardrails.check_steps`](guardrails.check_steps.md) — check a derivation one equality at a time; the first failing step with a witness and a hint at the hidden assumption.
- [`guardrails.lint`](guardrails.lint.md) — likely mistakes in a script, without running it.
- [`guardrails.handoff`](guardrails.handoff.md) — the job's state for a new agent or a person; format 'ws' replays it as a script, 'md' a report.
- [`checkSteps`](checkSteps.md) — True when every step follows from the previous one (certified).
