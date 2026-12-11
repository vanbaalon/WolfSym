"""Reference sources: jobs, handles and guardrails for agents (wolfsymb.jobs, wolfsymb.guardrails; PLAN-V4 §9.5-9.8,
open-items plan track C)."""

from build_reference import entry

G = ["jobs"]

GUIDE = dict(
    name="jobs",
    title="Jobs, handles and derivation checks",
    summary="""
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
""",
    sections=[("Jobs", ["jobs.submit", "jobs.status", "jobs.events", "jobs.peek", "jobs.pause", "jobs.resume",
                        "jobs.cancel", "jobs.extend_budget", "jobs.wait", "jobs.result", "jobs.list_jobs",
                        "jobs.estimate"]),
              ("Handles", ["jobs.store_handle", "jobs.value_of", "jobs.describe_handle", "jobs.terms_handle",
                           "jobs.compare_handles"]),
              ("Guardrails", ["guardrails.check_steps", "guardrails.lint", "guardrails.handoff", "checkSteps"])],
)

_SETUP = ("import os, tempfile\nos.environ['WOLFSYMB_HOME'] = tempfile.mkdtemp()\nfrom wolfsymb import jobs\n"
          "j = jobs.submit('r := expand((a + b)^4)\\ns := factor(r)')\njob = j['job']\nst = jobs.wait(job, 60)")


def _job(name, usage, text, details=(), examples=None, related=(), errors=None):
    return entry(f"jobs.{name}", [(usage, text)], module="wolfsymb.jobs", setup=_SETUP, details=list(details),
                 examples=examples or {}, related=list(related), guides=G, **({"errors": errors} if errors else {}))


ENTRIES = [
    _job("submit", "submit(script=None, op=None, args=(), budget=None, on_budget='pause', idempotency_key=None, "
                   "report='milestones', confirm=False, confirm_over_seconds=14400, stall_seconds=None, strict=False, "
                   "name=None)",
         "start a job in a detached worker; returns {'job': 'job:N', 'state': 'queued', ...} at once.",
         details=["`budget` = {'seconds': s, 'memory': '8GB'}; `on_budget` 'pause' or 'fail'.",
                  "The same `idempotency_key` returns the existing job (`existing: True`).",
                  "A budget above `confirm_over_seconds` (4 hours) raises E_CONFIRMATION_REQUIRED with the estimate "
                  "unless `confirm=True`.",
                  "`op` and `args` (texts) submit one call: submit(op='factor', args=['x^2 - 1'])."],
         examples={"Basic examples": ["j['state'], j['statements']", "st['state'], st['done']"]},
         errors={"E_CONFIRMATION_REQUIRED": "a budget above the policy limit without confirm=True",
                 "E_USAGE": "neither or both of script and op"},
         related=["jobs.status", "jobs.result", "jobs.estimate"]),
    _job("status", "status(job)", "the state: state, done, total, used_seconds, budget, statement, alerts, rss_mb, "
                                  "checkpoint; a job whose worker died is failed with resumable: True.",
         examples={"Basic examples": ["s = jobs.status(job)\ns['state'], s['done'], s['total']"]},
         related=["jobs.events", "jobs.peek"]),
    _job("events", "events(job, since=-1, mode='milestones', max_events=40)",
         "the events after seq `since`: plan, progress, state, checkpoint, alert, statement_failed, resumed, done.",
         details=["mode 'stream' gives every event, 'milestones' all but progress, 'digest' one summary.",
                  "At most `max_events` are returned; older ones are counted in `coalesced`, alerts are always kept."],
         examples={"Basic examples": ["[e['type'] for e in jobs.events(job, mode='stream')['events']]"]},
         related=["jobs.status"]),
    _job("peek", "peek(job, limit=10)", "the valid partial result now: completed values (summaries, handles), the "
                                        "running statement, kernel progress (op, unit, done, total, partial size).",
         examples={"Basic examples": ["[v['name'] for v in jobs.peek(job)['values']]"]},
         related=["jobs.status", "jobs.describe_handle"]),
    _job("pause", "pause(job)", "pause at the next statement or user-function call.", related=["jobs.resume"]),
    _job("resume", "resume(job)", "continue a paused job; a job whose worker is gone restarts from its last "
                                  "checkpoint in a new worker.", related=["jobs.pause", "jobs.cancel"]),
    _job("cancel", "cancel(job)", "stop at the kernel's next cooperative check; the checkpoint is kept.",
         related=["jobs.resume"]),
    _job("extend_budget", "extend_budget(job, seconds=None, memory=None)",
         "add time or memory to the budget without restarting.", related=["jobs.resume"]),
    _job("wait", "wait(job, timeout=60.0, until=TERMINAL)", "wait until the job reaches a final state (or `until`).",
         related=["jobs.result"]),
    _job("result", "result(job, wait_seconds=0.0)", "records, values with handles and summary of a finished job, or "
                                                    "its partial result.",
         examples={"Basic examples": ["r = jobs.result(job)\n[(v['name'], v['output']) for v in r['values']]"]},
         related=["jobs.status", "guardrails.handoff"]),
    _job("list_jobs", "list_jobs(limit=50)", "the jobs, newest first, with state and progress.",
         examples={"Basic examples": ["[x['state'] for x in jobs.list_jobs()]"]}),
    _job("estimate", "estimate(script)", "predicted time per statement and in total as ranges, with a quality "
                                         "(calibrated, rough or unknown) and risk flags.",
         details=["Calibrated: from earlier runs of the same statement with the same engine version.",
                  "Rough: from sizes where a formula is known (the terms of an expanded power of a sum)."],
         examples={"Basic examples": ["e = jobs.estimate('expand((x + y + z)^30)')\n"
                                      "e['statements'][0]['quality'], e['statements'][0]['terms']",
                                      "jobs.estimate('r := expand((a + b)^4)')['quality']"]}),
    _job("store_handle", "store_handle(value)", "store an Expr content-addressed; returns 'ex:<sha256>'.",
         examples={"Basic examples": ["from wolfsymb import api\njobs.store_handle(api.parse('x + 1'))[:11]"]},
         related=["jobs.value_of"]),
    _job("value_of", "value_of(handle)", "the Expr stored under a handle or a unique prefix of 8 or more hex digits.",
         examples={"Basic examples": ["h = jobs.result(job)['values'][1]['handle']\njobs.value_of(h[:12])"]}),
    _job("describe_handle", "describe_handle(handle, preview=300)", "type, size, terms and a preview of a stored value.",
         examples={"Basic examples": ["d = jobs.describe_handle(jobs.result(job)['values'][0]['handle'])\nd['terms']"]}),
    _job("terms_handle", "terms_handle(handle, offset=0, limit=20, max_chars=2000)", "a page of the terms of a stored sum.",
         examples={"Basic examples": ["jobs.terms_handle(jobs.result(job)['values'][0]['handle'], 0, 2)"]}),
    _job("compare_handles", "compare_handles(a, b, limit=20)", "terms only in a, only in b, and whether a − b is zero "
                                                               "(certified, or with a witness).",
         examples={"Basic examples": ["v = jobs.result(job)['values']\n"
                                      "jobs.compare_handles(v[0]['handle'], v[1]['handle'])['equal']"]}),
    entry("guardrails.check_steps", [("check_steps(steps, method='auto', seconds=20.0)",
                                      "check a derivation one equality at a time; the first failing step with a "
                                      "witness and a hint at the hidden assumption.")],
          module="wolfsymb.guardrails", setup="from wolfsymb.guardrails import check_steps",
          details=["`equal` is True only when certified, False only with an exact witness point, None when undecided.",
                   "The hint names a symbol whose fixing at a small integer makes the step hold.",
                   "method='tensor' compares declared tensor expressions with tensor_equal."],
          examples={"Basic examples": ["check_steps(['(x + 1)^2', 'x^2 + 2*x + 1'])['ok']",
                                       "check_steps(['g*D*(D - 2)', 'g*D^2 - 2*g*D', '2*g*D - 4*g', '-2*g'])"
                                       "['first_failure']"]},
          related=["checkSteps", "equivalent", "tensor_equal"], guides=G),
    entry("guardrails.lint", [("lint(script)", "likely mistakes in a script, without running it.")],
          module="wolfsymb.guardrails", setup="from wolfsymb.guardrails import lint",
          details=["The static check's diagnostics (parse errors, W_SPELL) plus W_UNUSED, W_REDEFINED, "
                   "W_NEAR_DUPLICATE, W_MIXED_DIMENSIONS and W_CONVENTION_UNSET."],
          examples={"Basic examples": ["[d['code'] for d in lint('a := 1\\na := 2\\nprint(a)')['diagnostics']]",
                                       "[d['code'] for d in lint('alpha := 1\\nalhpa := 2\\nprint(alpha, alhpa)')"
                                       "['diagnostics']]"]},
          related=["guardrails.check_steps"], guides=G),
    entry("guardrails.handoff", [("handoff(job, format='json')", "the job's state for a new agent or a person; "
                                                                 "format 'ws' replays it as a script, 'md' a report.")],
          module="wolfsymb.guardrails", setup=_SETUP + "\nfrom wolfsymb.guardrails import handoff",
          details=["json: state, named values with handles, failures, open questions, the next call."],
          examples={"Basic examples": ["h = handoff(job)\nh['state'], sorted(h['named'])",
                                       "print(handoff(job, format='ws').split('\\n', 2)[2])"]},
          related=["jobs.result"], guides=G),
    entry("checkSteps", [("checkSteps(list(step1, step2, ...))", "True when every step follows from the previous "
                                                                "one (certified).")],
          module="wolfsymb.script", details=["The script form of `guardrails.check_steps` (only the verdict)."],
          examples={"Basic examples": ["%ws\ncheckSteps(list((x + 1)^2, x^2 + 2*x + 1))",
                                       "%ws\ncheckSteps(list(2*g*D - 4*g, -2*g))"]},
          related=["guardrails.check_steps"], guides=G),
]
