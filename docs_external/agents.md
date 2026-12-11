# WolfSymb for AI agents

Everything an agent needs is generated from the same records as the human reference
(`python/wolfsymb/_help.json`, built by `tools/build_reference.py`), so the machine views never disagree with
the [reference pages](reference/index.md) or with `help()`.

## Four ways in

- **Digest** (`docs_external/llms.txt`, `wolfsymb digest`, `wolfsymb.agent.digest()`): under 40 KB, one line
  per function (`signature — summary`) grouped by guide. Put it in the context; fetch details on demand.
- **Full cards**: `wolfsymb help NAME --json` (one record: usage, options with types/defaults/text, returns,
  conventions, error codes, examples with real outputs); `wolfsymb help '*pattern*' --json` lists names,
  `wolfsymb help --search WORDS --json` ranks them; Mathematica names work. In Python, `info(name).to_json()`.
- **API index**: `wolfsymb describe-api [-o api.json]` (or `wolfsymb.agent.describe_api()`) writes schema
  `wolfsymb-api/1`: every function with a JSON Schema of its parameters (positional ones from the Python
  signature, documented options with defaults and text), surfaces (`python`, `script`), examples, error codes,
  aliases, status and trust; plus the guides, the script builtin table, the error registry (with classes),
  the warning messages, the error payload fields and the introspection functions.
- **MCP server**: `wolfsymb mcp` (or `python -m wolfsymb mcp`), JSON-RPC 2.0 over stdio, no extra packages.

All commands are listed in [the `wolfsymb` command](cli.md).

## Registering the MCP server

Any MCP client takes a command and arguments, for example in `.mcp.json` or Claude Code's `claude mcp add`:

```json
{"mcpServers": {"wolfsymb": {"command": "/path/to/.venv/bin/wolfsymb", "args": ["mcp"]}}}
```

or `"command": "python", "args": ["-m", "wolfsymb", "mcp"]` (with the environment where wolfsymb is installed).

| Tool | Arguments | Result |
|---|---|---|
| `search` | `query` (words or glob), `limit` (default 10) | ranked names with summaries and usage forms |
| `spec` | `name` (name, alias or Mathematica name) | the full record, parameter JSON Schema, surfaces; unknown name: `isError` with `did_you_mean` |
| `run` | `script`, `seconds` (default 30, at most 600), `strict` | per-statement records `{line, statement, ok, output, messages, error}`, a summary, captured stdout |
| `check` | `script` or `expression` | script diagnostics (line, column, code, `did_you_mean`), or `describe` of the parsed expression |
| `explain` | `code` (`E_ARITY`, `W_SPELL`, `General::spell1`) | meaning, causes, fixes |
| `session` | `action` (`list`, `where`, `pause`, `memo`, `describe`, `eval`, ...), `pid`, and the action's arguments | works with a running session, also while its Mathematica kernel is blocked; see [the side channel](#the-session-side-channel-working-with-a-long-calculation) |
| `job` | `action` (`submit`, `status`, `events`, `peek`, `pause`, `resume`, `cancel`, `extend`, `result`, `wait`, `list`, `estimate`, `handoff`), `job`, and the action's arguments | long computations that outlive the connection; see [jobs](#jobs-long-computations-that-outlive-the-connection) |
| `handle` | `action` (`describe`, `terms`, `value`, `compare`), `handle` (`ex:…`, or `a` and `b`) | a value a job stored, without re-evaluating text |
| `check_steps` | `steps` (a list of expressions), `method` | the first step that does not follow, with an exact witness and a hint at the hidden assumption |
| `lint` | `script` | likely mistakes before running: misspellings, unused or overwritten values, near-duplicate names, mixed dimensions, unset conventions |

Results carry `content` (text), `structuredContent` (the same data as JSON) and `isError`. `run` executes every
statement even when one fails, enforces the time limit (an exceeded budget is an `E_BUDGET_TIME` record, not a
crash), and does not keep state between calls. Scripts use the `.ws` language: one statement per line, powers
as `x^2`, unbound names are symbols ([scripts guide](reference/guide-scripts.md)).

## Errors and recovery

Every error is a payload `{code, class, message, where, hint, did_you_mean, doc, data}`: the same in Python
(`err.to_dict()`), in `wolfsymb run --json` records and in the MCP tools; `wolfsymb check --json`
diagnostics carry the same `code`, `hint` and `did_you_mean` with a line and column. The fields and the codes are described in [help, errors and messages](help-and-errors.md#the-error-payload)
and [error and message codes](errors/index.md). The recovery pattern:

1. Read `did_you_mean`: a misspelt function (`integrat`) lists `integrate`; retry with it.
2. Read `hint`: the accepted forms, the valid options, or the assumption to add.
3. Call `explain(code)` for the causes and fixes, and `spec(name)` for the contract of the function involved.
4. Use `check` to validate the corrected script before running it.

Warnings are messages with `W_*` codes (`W_PRINCIPAL`: a principal value; `W_IDENTIFIED`: a closed form found
numerically, not proved; `W_HEURISTIC`: a value without certified enclosure). They arrive in the `messages`
field of each statement record; treat them as qualifications of the result.

Inspect big values with `describe`, `stats`, `poly_info` and `domain_info` instead of printing them, and
test features with `capabilities()['functions']` rather than the version number.

## Jobs: long computations that outlive the connection

`run` is for calls that finish within its time limit. A longer computation is a **job** (PLAN-V4 §9.5): `job`
with `action: "submit"` returns `job:N` at once, and a detached worker process runs the script statement by
statement, so the job survives the MCP connection, the agent's context and the shell that started it.

```json
{"action": "submit", "script": "r := expand((a + b + c)^40)\ns := factor(r)", "seconds": 3600, "memory": "8GB",
 "on_budget": "pause", "idempotency_key": "cubic-40"}
```

| Need | Action |
|---|---|
| How long will it take? | `estimate`: a time range per statement, "calibrated" from earlier runs of the same statement, "rough" from sizes (terms of an expanded power), else unknown; risk flags |
| How far is it? | `status` (state, statement k of n, budget used, memory, alerts); `events` (`since`, `mode`: `milestones` by default, `stream`, `digest`) |
| What is done so far? | `peek`: completed values with handles, the running statement, kernel progress (`stream_expand`: products done of total, terms merged so far) |
| More time or memory | `extend` (`seconds`, `memory`): no restart |
| Stop and look, then continue | `pause` / `resume` |
| It crashed, or the machine restarted | `status` says `failed`, `resumable: true`; `resume` continues from the last checkpoint (statements after it run again, with the same values) |
| Give up | `cancel` (the checkpoint stays; `resume` continues later) |
| Pass it on | `handoff`: state, named values with handles, failures, open questions (`format`: `json`, `ws` replayable script, `md`) |

States: `queued → running ⇄ paused → succeeded | failed | cancelled | budget_exhausted`. A statement that runs
into the budget is stopped at the kernel's next check; with `on_budget: "pause"` the job waits for `extend` and
`resume` (the statement runs again), with `"fail"` it ends as `budget_exhausted` with the completed statements as
its partial result. Alerts arrive whatever the reporting mode: `budget_80`, `projected_overrun` (the time left
cannot cover the rest at the rate so far), `stall` (a statement much slower than its earlier runs, or over five
minutes), `memory_pressure`, `budget_exhausted`, `checkpoint_failed`. The same `idempotency_key` returns the
existing job, and a budget over four hours needs `confirm: true` (`E_CONFIRMATION_REQUIRED`, with the
estimate), so an agent does not start a day-long run without its user agreeing.

Every value a job produces is stored under a content-addressed handle (`ex:` and the SHA-256 digest of its
normal form; any unique prefix of 8 or more hex digits works): `handle` with `describe`, `terms` (pages of a large
sum), `value` and `compare`, and `check` with `expression: "ex:…"`, work on it without re-evaluating anything.
Jobs live in files under `WOLFSYMB_HOME` (default `~/Library/Caches/WolfSymb/agent` on macOS, `~/.cache/wolfsymb`
elsewhere): `spec.json`, `state.json`, `events.jsonl`, `control.jsonl`, `checkpoint.pkl`, `result.json`. From the
shell: [`wolfsymb job`](cli.md#job); from Python: `wolfsymb.jobs`.

## Checking derivations: check_steps and lint

`check_steps` verifies a derivation one equality at a time and stops at the first step that does not follow:

```json
{"steps": ["g*D*(D - 2)", "g*D^2 - 2*g*D", "2*g*D - 4*g", "-2*g"]}
```

gives step 1 → 2 `equal: false` with the witness `{"D": "-5", "g": "6"}` and the hint "the step holds only when
D = 2". `equal` is true only when certified and false only with an exact witness; otherwise it is null and the
step is reported as undecided. `lint` reads a script without running it and reports likely mistakes with `W_`
codes; fix them, or say why they are intended, before submitting a long job.

## The session side channel: working with a long calculation

An agent that drives Mathematica cannot ask a kernel that is blocked in a long `WolfSymb[...]` call anything. The
WolfSymb session behind it has a side channel for exactly this (PLAN-V4 §9: jobs are observable, interruptible and
inspectable), reachable while the call runs:

- MCP: the tool `session` with an `action`: `list`, `where`, `stats`, `pause`, `resume`, `cancel`, `profile`,
  `monitor`, `definitions`, `memo`, `describe`, `terms`, `value`, `compare`, `eval`, `checkpoint`, `ops`.
- Shell: `wolfsymb session list`, `wolfsymb session PID OP ...` (see [the CLI](cli.md#session)).
- Mathematica, between calls: `WolfSymbSession[op, <|...|>]`; `WolfSymbSessionPID[]` is the pid to hand to an agent.

What it adds to a Mathematica workflow:

| Need | Operation |
|---|---|
| Is it still working, and on what? | `where`: statement, user functions with small arguments (`rho[26, 1, …] » polarCoeff[26, 6, …]`), operations (`series » expand`), library line, C++ call |
| Where does the time go? | `profile` on, then `where` or the reply: shares per function, operation, line, C++ call (10 ms sampling, under 0.1% slower) |
| Stop and look, then continue | `pause` / `resume`: at the next statement, function call or evaluation step, and inside a long kernel (C++) loop at its next cancellation point; the reply says how many kernel threads wait |
| Which parts are done? | `memo rho`: the arguments already computed, with the size of each value |
| Inspect a huge intermediate without moving it into Mathematica | `describe`, `terms` (page through a sum), `value` (truncated), `compare` |
| Ask a question about the live state | `eval 'Length[QmackRules[26]]'`: Mathematica input evaluated beside the call, read-only: names it binds, memo values it stores and definitions it changes stay in its copy of the session |
| Keep the work of a long run | `checkpoint path`: definitions and memo values saved while it runs |
| Give up without losing the session | `cancel` |

A status file (`monitor`, or `WolfSymbMonitor["status.json"]` from Mathematica, or `WOLFSYMB_STATUS_FILE`) is the
read-only alternative for agents that only read files.

## Watching a long calculation in the Mathematica session

An agent that drives Mathematica cannot ask a kernel that is blocked in a long `WolfSymb[...]` call what it is doing.
`WolfSymbMonitor["/path/status.json"]` (or `$WolfSymbStatusFile` before the session starts, or the environment
variable `WOLFSYMB_STATUS_FILE` of the server) makes the WolfSymb server rewrite that file every 2 seconds:
elapsed and CPU time, resident and peak memory, the input of the running request, and `"where"`: the statement, the
user functions it is inside (`rho[26, 1, …] » polarCoeff[26, 6, …]`), the innermost script operations
(`series`, `expand`), the library frames and the C++ operation in progress. Read it with any file tool. With
`"Profile" -> True` the file also holds a sampled profile (every 10 ms, under 0.1% slower). Other clients of
`wolfsymb mathematica-server` get the same data from the `where`, `stats` and `configure` requests, answered while
a request runs, and can stop a request with `cancel` without losing the session (see
[WolfSymb in Mathematica](mathematica.md#long-calls-progress-print-and-cancelling)).
