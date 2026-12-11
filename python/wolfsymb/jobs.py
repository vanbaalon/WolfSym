"""Long-running jobs for agents and people (PLAN-V4 §9.5; open-items plan track C1-C4, C6).

    j = submit("r := expand((a + b + c)^40)\\nterms(r)", budget={"seconds": 3600, "memory": "8GB"})
    status(j["job"])          state, statement k of n, budget used, alerts, rss
    events(j["job"])          plan, progress, checkpoints, alerts, completion (JSON records with seq)
    peek(j["job"])            completed values (summaries and handles), the running statement, kernel progress
    pause / resume / cancel / extend_budget(job, seconds=..., memory=...)
    result(j["job"], wait=60) the records and handles once finished (or the partial result)

A job is a WolfSymb script run statement by statement by a detached worker process (``python -m wolfsymb
job-worker``), so it outlives the connection, the MCP server or the shell that started it. Everything is in files
under the job's directory (``jobs_dir()``: WOLFSYMB_HOME/jobs, else the user cache directory):

    spec.json      the request (script, budget, on_budget, idempotency key, reporting)
    state.json     the current state, rewritten atomically by the worker (and the watchdog, every second)
    events.jsonl   append-only events: plan, progress, state, checkpoint, alert, done; ``seq`` strictly increasing
    control.jsonl  commands for the worker (pause, resume, cancel, extend), appended by clients
    checkpoint.pkl the interpreter state at the last checkpoint (bindings, assumptions, value records)
    result.json    the final records and handles

Lifecycle: queued → running ⇄ paused → succeeded | failed | cancelled | budget_exhausted. A statement that runs into
the time or memory budget is stopped at the kernel's next cooperative check; with on_budget="pause" the job then
waits (state paused, reason "budget") for extend_budget and resume, which run that statement again; with
on_budget="fail" it ends as budget_exhausted with the completed statements as its partial result. A job whose
worker died (a crash, a reboot) is reported as failed with ``resumable: true``; resume() starts a new worker from
the last checkpoint, and the remaining statements give the same values as an uninterrupted run (digests compared
in the tests). Checkpoints: after the first statement, after any of 1 s or more, before a pause and at the end;
otherwise only while they cost at most 5% of the time since the last one. Alerts are never suppressed: budget_80, projected_overrun, stall, memory_pressure.

Handles (C6): every Expr value a job produces is stored content-addressed (``ex:<digest>``, the SHA-256 digest of
its L0 form) under WOLFSYMB_HOME/store; describe_handle, terms_handle, compare_handles and value_of take a handle
(any unique prefix of at least 8 hex digits) instead of re-evaluating text.

estimate(script) predicts each statement's time as a range: "calibrated" from earlier jobs that ran the same
statement (timings.jsonl, keyed by statement text and engine version), else "rough" from sizes where a formula is
known (the number of terms of an expanded power of a sum), else unknown, with risk flags.
"""

from __future__ import annotations

import contextlib
import hashlib
import io
import json
import math
import os
import re
import signal
import subprocess
import sys
import threading
import time

__all__ = ["submit", "status", "events", "peek", "pause", "resume", "cancel", "extend_budget", "result", "wait",
           "list_jobs", "estimate", "jobs_dir", "store_handle", "value_of", "describe_handle", "terms_handle",
           "compare_handles", "run_worker"]

TERMINAL = ("succeeded", "failed", "cancelled", "budget_exhausted")
ACTIVE = ("queued", "running", "paused")
_UNITS = {"": 1, "B": 1, "K": 1e3, "KB": 1e3, "M": 1e6, "MB": 1e6, "G": 1e9, "GB": 1e9, "T": 1e12, "TB": 1e12,
          "KIB": 2 ** 10, "MIB": 2 ** 20, "GIB": 2 ** 30}


# ---------------------------------------------------------------- places

def home() -> str:
    d = os.environ.get("WOLFSYMB_HOME")
    if not d:
        if sys.platform == "darwin":
            d = os.path.expanduser("~/Library/Caches/WolfSymb/agent")
        else:
            d = os.path.join(os.environ.get("XDG_CACHE_HOME") or os.path.expanduser("~/.cache"), "wolfsymb")
    os.makedirs(d, mode=0o700, exist_ok=True)
    return d


def jobs_dir() -> str:
    d = os.path.join(home(), "jobs")
    os.makedirs(d, exist_ok=True)
    return d


def _store_dir() -> str:
    d = os.path.join(home(), "store", "ex")
    os.makedirs(d, exist_ok=True)
    return d


def _job_path(job: str) -> str:
    from .errors import UsageError
    n = str(job).split(":", 1)[-1]
    if not n.isdigit():
        raise UsageError(f"not a job id: {job!r} (job:N)")
    p = os.path.join(jobs_dir(), n)
    if not os.path.isdir(p):
        raise UsageError(f"no job {job!r}", did_you_mean=[j["job"] for j in list_jobs(limit=3)])
    return p


def _write_json(path: str, data) -> None:
    tmp = f"{path}.{os.getpid()}.{threading.get_ident()}.tmp"
    with open(tmp, "w") as fh:
        json.dump(data, fh, default=str)
    os.replace(tmp, path)


def _read_json(path: str, default=None):
    for _ in range(3):
        try:
            with open(path) as fh:
                return json.load(fh)
        except FileNotFoundError:
            return default
        except json.JSONDecodeError:      # a writer is replacing it; atomic replace makes this rare
            time.sleep(0.01)
    return default


def _now() -> str:
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def _bytes(v) -> int | None:
    if v is None:
        return None
    if isinstance(v, (int, float)):
        return int(v)
    m = re.fullmatch(r"\s*([0-9.]+)\s*([A-Za-z]*)\s*", str(v))
    if not m or m.group(2).upper() not in _UNITS:
        from .errors import UsageError
        raise UsageError(f"memory budget {v!r}: a number of bytes or a size such as '8GB'")
    return int(float(m.group(1)) * _UNITS[m.group(2).upper()])


def _alive(pid) -> bool:
    if not pid:
        return False
    try:
        os.kill(int(pid), 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    try:                                   # a zombie child of this process counts as dead
        done, _ = os.waitpid(int(pid), os.WNOHANG)
        if done:
            return False
    except ChildProcessError:
        pass
    return True


# ---------------------------------------------------------------- handles (C6)

def store_handle(value) -> str | None:
    """Store an Expr content-addressed; returns its handle "ex:<sha256>" (None for values that are not Exprs)."""
    from . import api
    if not isinstance(value, api.Expr):
        return None
    h = api.digest(value)
    path = os.path.join(_store_dir(), h + ".cbor")
    if not os.path.exists(path):
        tmp = f"{path}.{os.getpid()}.tmp"
        with open(tmp, "wb") as fh:
            fh.write(api.serialize(value))
        os.replace(tmp, path)
    return "ex:" + h


def _resolve_handle(handle: str) -> str:
    from .errors import UsageError
    h = str(handle)
    if h.startswith("ex:"):
        h = h[3:]
    if not re.fullmatch(r"[0-9a-f]{8,64}", h):
        raise UsageError(f"not a handle: {handle!r} (ex: followed by at least 8 hex digits)")
    found = [f[:-5] for f in os.listdir(_store_dir()) if f.startswith(h) and f.endswith(".cbor")]
    if not found:
        raise UsageError(f"no stored value {handle!r}")
    if len(found) > 1:
        raise UsageError(f"handle prefix {handle!r} is ambiguous ({len(found)} values)")
    return found[0]


def value_of(handle: str):
    """The Expr stored under a handle (or a unique prefix of it)."""
    from . import api
    h = _resolve_handle(handle)
    with open(os.path.join(_store_dir(), h + ".cbor"), "rb") as fh:
        return api.deserialize(fh.read())


def describe_handle(handle: str, preview: int = 300) -> dict:
    from .session_channel import _summary
    out = _summary(value_of(handle), preview)
    out["handle"] = "ex:" + _resolve_handle(handle)
    return out


def terms_handle(handle: str, offset: int = 0, limit: int = 20, max_chars: int = 2000) -> dict:
    from . import _core, api
    from .session_channel import _pieces, _text
    v = value_of(handle)
    if isinstance(v, api.Expr) and v.kind == "add":
        return {"total": _core.term_count(v), "offset": offset,
                "items": [_text(x, max_chars)[0] for x in _core.term_slice(v, offset, limit)]}
    pieces = _pieces(v)
    return {"total": len(pieces), "offset": offset, "items": [_text(x, max_chars)[0] for x in pieces[offset:offset + limit]]}


def compare_handles(a: str, b: str, limit: int = 20) -> dict:
    """Structured difference of two stored values: terms only in a, only in b, and whether a − b is zero."""
    from . import api
    from .session_channel import _pieces, _text
    va, vb = value_of(a), value_of(b)
    pa, pb = _pieces(va), _pieces(vb)
    sa, sb = set(map(str, pa)), set(map(str, pb))
    only_a = [x for x in pa if str(x) not in sb]
    only_b = [x for x in pb if str(x) not in sa]
    out = {"terms_a": len(pa), "terms_b": len(pb), "only_in_a": len(only_a), "only_in_b": len(only_b),
           "sample_only_in_a": [_text(x, 300)[0] for x in only_a[:limit]],
           "sample_only_in_b": [_text(x, 300)[0] for x in only_b[:limit]]}
    r = api.equivalent(va, vb, evidence=True)
    out["equal"] = r["value"] if r["value"] in (True, False) else None
    out["trust"] = r.get("trust")
    if r.get("witness"):
        out["witness"] = {str(k): str(v) for k, v in r["witness"].items()}
    return out


# ---------------------------------------------------------------- estimates (C4)

def _engine() -> str:
    from . import __version__
    return __version__


def _statement_key(text: str) -> str:
    return hashlib.sha256(f"{_engine()}\n{text.strip()}".encode()).hexdigest()[:32]


def _timings() -> dict:
    out = {}
    path = os.path.join(home(), "timings.jsonl")
    try:
        with open(path) as fh:
            for line in fh:
                try:
                    r = json.loads(line)
                except json.JSONDecodeError:
                    continue
                out.setdefault(r["key"], []).append(r)
    except FileNotFoundError:
        pass
    return out


def _record_timing(text: str, seconds: float, rss_mb: float) -> None:
    with open(os.path.join(home(), "timings.jsonl"), "a") as fh:
        fh.write(json.dumps({"key": _statement_key(text), "seconds": round(seconds, 6), "rss_mb": round(rss_mb, 1),
                             "time": _now()}) + "\n")


_POWER = re.compile(r"expand\(\s*\((?P<sum>[^()]*)\)\s*\^\s*(?P<n>\d+)\s*\)")


def _rough(text: str) -> dict:
    """Size-based ranges for statement shapes with a known output size; None when nothing is known."""
    m = _POWER.search(text)
    if m:
        k = len([t for t in re.split(r"[+-]", m.group("sum")) if t.strip()])
        n = int(m.group("n"))
        terms = math.comb(n + k - 1, k - 1)
        # measured on the dense FLINT path and on term streams (benchmarks B10): 0.3-3 µs per output term
        lo, hi = max(terms * 3e-7, 1e-4), max(terms * 3e-6 + 0.05, 1e-3)
        flags = []
        if terms > 10 ** 7:
            flags.append(f"output of {terms:,} terms: consider expand_to_file")
        return {"seconds": [lo, hi], "terms": terms, "quality": "rough", "method": "multinomial term count",
                "risk": flags, "peak_mb": [terms * 40 / 1e6, terms * 400 / 1e6]}
    return None


def estimate(script: str) -> dict:
    """Predicted time per statement and in total, as ranges with a quality ("calibrated", "rough" or
    "unknown") and risk flags."""
    from .script import _statements
    hist = _timings()
    rows, total_lo, total_hi, unknown = [], 0.0, 0.0, 0
    for line, stmt in _statements(script):
        past = hist.get(_statement_key(stmt))
        if past:
            ts = [r["seconds"] for r in past[-5:]]
            row = {"line": line, "statement": stmt[:120], "seconds": [min(ts) * 0.8, max(ts) * 1.25],
                   "quality": "calibrated", "runs": len(past), "peak_mb": max(r["rss_mb"] for r in past[-5:])}
        else:
            r = _rough(stmt)
            row = {"line": line, "statement": stmt[:120], **(r or {"seconds": None, "quality": "unknown"})}
        if row["seconds"] is None:
            unknown += 1
        else:
            total_lo += row["seconds"][0]
            total_hi += row["seconds"][1]
        rows.append(row)
    quality = ("unknown" if unknown == len(rows) else "rough" if unknown or any(r["quality"] == "rough" for r in rows)
               else "calibrated")
    return {"statements": rows, "seconds": [total_lo, total_hi] if unknown < len(rows) else None,
            "unknown_statements": unknown, "quality": quality,
            "risk": [f for r in rows for f in r.get("risk", [])]}


# ---------------------------------------------------------------- client side

def _new_job_dir() -> tuple[str, str]:
    root = jobs_dir()
    n = 1 + max([int(d) for d in os.listdir(root) if d.isdigit()] or [0])
    while True:
        try:
            os.mkdir(os.path.join(root, str(n)))
            return f"job:{n}", os.path.join(root, str(n))
        except FileExistsError:
            n += 1


def _spawn(path: str) -> int:
    log = open(os.path.join(path, "worker.log"), "ab")
    env = dict(os.environ)
    env["WOLFSYMB_HOME"] = home()
    p = subprocess.Popen([sys.executable, "-m", "wolfsymb", "job-worker", path], stdin=subprocess.DEVNULL,
                         stdout=log, stderr=log, start_new_session=True, close_fds=True, env=env)
    log.close()
    return p.pid


def submit(script: str | None = None, op: str | None = None, args=(), budget: dict | None = None,
           on_budget: str = "pause", idempotency_key: str | None = None, report: str = "milestones",
           confirm: bool = False, confirm_over_seconds: float = 4 * 3600, stall_seconds: float | None = None,
           strict: bool = False, name: str | None = None) -> dict:
    """Start a job; returns {"job": "job:N", "state", ...} at once. ``script`` is WolfSymb script text, or give
    ``op`` and ``args`` (texts) for one call. ``budget`` = {"seconds": s, "memory": "8GB"}; ``on_budget`` is
    "pause" (wait for extend_budget/resume) or "fail". The same ``idempotency_key`` returns the existing job. A
    budget above ``confirm_over_seconds`` needs ``confirm=True`` (E_CONFIRMATION_REQUIRED with the estimate).

    ``report`` is recorded as the job's preferred events mode. ``stall_seconds`` sets when a running statement
    raises the stall alert (default: three times its slowest earlier run plus 5 s, else 300 s). ``strict`` runs the
    script in strict mode. ``name`` labels the job in list_jobs and handoff (the file name from the CLI)."""
    from .errors import ConfirmationRequiredError, UsageError
    if (script is None) == (op is None):
        raise UsageError("submit takes a script or an op (with args)")
    if op is not None:
        if not re.fullmatch(r"[A-Za-z][A-Za-z0-9]*", str(op)):
            raise UsageError(f"op must be a function name, not {op!r}")
        script = f"{op}({', '.join(str(a) for a in args)})"
    if on_budget not in ("pause", "fail"):
        raise UsageError("on_budget is 'pause' or 'fail'")
    budget = dict(budget or {})
    seconds = budget.get("seconds")
    memory = _bytes(budget.get("memory"))
    if idempotency_key:
        kfile = os.path.join(jobs_dir(), "keys", hashlib.sha256(str(idempotency_key).encode()).hexdigest()[:32])
        os.makedirs(os.path.dirname(kfile), exist_ok=True)
        try:
            with open(kfile) as fh:
                existing = fh.read().strip()
            if existing:
                st = status(existing)
                st["existing"] = True
                return st
        except FileNotFoundError:
            pass
    from .script import _statements
    stmts = list(_statements(script))
    if not stmts:
        raise UsageError("the script has no statements")
    if seconds is not None and seconds > confirm_over_seconds and not confirm:
        raise ConfirmationRequiredError(
            f"a budget of {seconds} s is above the policy limit of {confirm_over_seconds} s: resubmit with "
            "confirm=True after your user agrees", data={"estimate": estimate(script), "budget": budget})
    job, path = _new_job_dir()
    spec = {"job": job, "script": script, "statements": len(stmts), "budget": {"seconds": seconds, "memory": memory},
            "on_budget": on_budget, "idempotency_key": idempotency_key, "report": report, "strict": bool(strict),
            "stall_seconds": stall_seconds, "name": name, "engine": _engine(), "submitted": _now()}
    _write_json(os.path.join(path, "spec.json"), spec)
    _write_json(os.path.join(path, "state.json"), {"job": job, "state": "queued", "done": 0, "total": len(stmts),
                                                   "updated": _now()})
    open(os.path.join(path, "control.jsonl"), "a").close()
    if idempotency_key:
        try:
            fd = os.open(kfile, os.O_WRONLY | os.O_CREAT | os.O_EXCL)
            os.write(fd, job.encode())
            os.close(fd)
        except FileExistsError:                       # a concurrent submit won: use its job
            with open(kfile) as fh:
                other = fh.read().strip()
            import shutil
            shutil.rmtree(path, ignore_errors=True)
            st = status(other)
            st["existing"] = True
            return st
    pid = _spawn(path)
    st = _read_json(os.path.join(path, "state.json"), {})
    if st.get("state") == "queued":
        st["pid"] = pid
        _write_json(os.path.join(path, "state.json"), st)
    return {"job": job, "state": "queued", "statements": len(stmts), "pid": pid, "dir": path}


def status(job: str) -> dict:
    """The job's state; a job whose worker is gone while it was active is reported failed and resumable."""
    path = _job_path(job)
    st = _read_json(os.path.join(path, "state.json"), {}) or {}
    if st.get("state") in ACTIVE and st.get("pid") and not _alive(st["pid"]):
        time.sleep(0.05)
        st = _read_json(os.path.join(path, "state.json"), {}) or {}
        if st.get("state") in ACTIVE and not _alive(st.get("pid")):
            st.update({"state": "failed", "reason": "worker_exited", "resumable": True})
    st["job"] = st.get("job") or f"job:{os.path.basename(path)}"
    return st


def _control(job: str, cmd: dict) -> None:
    path = _job_path(job)
    with open(os.path.join(path, "control.jsonl"), "a") as fh:
        fh.write(json.dumps({**cmd, "time": _now()}) + "\n")


def _read_events(path: str) -> list:
    out = []
    try:
        with open(os.path.join(path, "events.jsonl")) as fh:
            for line in fh:
                try:
                    out.append(json.loads(line))
                except json.JSONDecodeError:
                    pass                               # a line being written
    except FileNotFoundError:
        pass
    return out


_MILESTONES = ("plan", "state", "checkpoint", "alert", "done", "resumed", "statement_failed")


def events(job: str, since: int = -1, mode: str = "milestones", max_events: int = 40) -> dict:
    """Events with seq > since. mode: "stream" (all), "milestones" (plan, state changes, checkpoints, alerts,
    completion; alerts always), "digest" (one summary). At most ``max_events``: older ones are coalesced into a
    count, never silently dropped."""
    path = _job_path(job)
    evs = [e for e in _read_events(path) if e.get("seq", -1) > since]
    if mode == "digest":
        st = status(job)
        alerts = [e for e in evs if e["type"] == "alert"]
        return {"job": st["job"], "digest": {"state": st.get("state"), "done": st.get("done"), "total": st.get("total"),
                                             "used_seconds": st.get("used_seconds"), "alerts": alerts[-5:],
                                             "events": len(evs)},
                "last_seq": evs[-1]["seq"] if evs else since}
    if mode == "milestones":
        evs = [e for e in evs if e["type"] in _MILESTONES]
    elif mode != "stream":
        from .errors import UsageError
        raise UsageError("mode is stream, milestones or digest")
    coalesced = max(0, len(evs) - max_events)
    alerts_hidden = [e for e in evs[:coalesced] if e["type"] == "alert"]
    shown = alerts_hidden + evs[coalesced:]                 # alerts are never suppressed
    return {"job": f"job:{os.path.basename(path)}", "events": shown, "coalesced": coalesced - len(alerts_hidden),
            "last_seq": evs[-1]["seq"] if evs else since}


def peek(job: str, limit: int = 10) -> dict:
    """The best valid partial result now: completed statements (summaries, handles), the running statement with
    its elapsed time and kernel progress (operation, units done of total, partial result size), the last
    checkpoint."""
    path = _job_path(job)
    st = status(job)
    done = _read_json(os.path.join(path, "values.json"), []) or []
    out = {"job": st["job"], "state": st.get("state"), "done": st.get("done"), "total": st.get("total"),
           "values": done[-limit:], "values_total": len(done), "running": st.get("statement"),
           "kernel": st.get("kernel"), "where": st.get("where"), "checkpoint": st.get("checkpoint"),
           "partial": {"available": bool(done), "trust": "exact: completed statements only"}}
    return out


def pause(job: str) -> dict:
    """Pause at the next statement or user-function call (a kernel loop runs to its end first)."""
    _control(job, {"op": "pause"})
    return status(job)


def cancel(job: str) -> dict:
    """Stop the job at the kernel's next cooperative check; the checkpoint is kept (resume continues from it)."""
    st = status(job)
    if st.get("state") in ACTIVE and _alive(st.get("pid")):
        _control(job, {"op": "cancel"})
    elif st.get("state") not in TERMINAL or st.get("resumable"):
        path = _job_path(job)
        st.update({"state": "cancelled", "reason": "cancelled", "updated": _now()})
        _write_json(os.path.join(path, "state.json"), st)
    return status(job)


def extend_budget(job: str, seconds: float | None = None, memory=None) -> dict:
    """Add ``seconds`` and/or ``memory`` to the job's budget, without restarting it."""
    path = _job_path(job)
    st = status(job)
    if st.get("state") in ACTIVE and _alive(st.get("pid")):
        _control(job, {"op": "extend", "seconds": seconds, "memory": _bytes(memory)})
    else:                                       # applied when it is resumed
        spec = _read_json(os.path.join(path, "spec.json"))
        b = spec["budget"]
        if seconds is not None:
            b["seconds"] = (b.get("seconds") or st.get("used_seconds") or 0) + seconds
        if memory is not None:
            b["memory"] = (b.get("memory") or 0) + _bytes(memory)
        _write_json(os.path.join(path, "spec.json"), spec)
    return status(job)


def resume(job: str) -> dict:
    """Continue a paused job; a job whose worker is gone (crash, reboot, budget_exhausted, cancelled) restarts
    from its last checkpoint in a new worker."""
    path = _job_path(job)
    st = status(job)
    if st.get("state") in ACTIVE and _alive(st.get("pid")):
        _control(job, {"op": "resume"})
        return status(job)
    if st.get("state") == "succeeded":
        return st
    # a fresh worker: it reads checkpoint.pkl and starts after the last completed statement; commands sent to the
    # dead worker are dropped
    ctl = os.path.join(path, "control.jsonl")
    st.update({"state": "queued", "reason": "resume", "resumable": False, "updated": _now(),
               "control_offset": os.path.getsize(ctl) if os.path.exists(ctl) else 0})
    _write_json(os.path.join(path, "state.json"), st)
    pid = _spawn(path)
    st["pid"] = pid
    cur = _read_json(os.path.join(path, "state.json"), {})
    if cur.get("state") == "queued":
        cur["pid"] = pid
        _write_json(os.path.join(path, "state.json"), cur)
    return status(job)


def wait(job: str, timeout: float = 60.0, until=TERMINAL) -> dict:
    """Wait (polling the state file) until the job reaches one of ``until`` or ``timeout`` seconds pass."""
    end = time.monotonic() + timeout
    while True:
        st = status(job)
        if st.get("state") in until or time.monotonic() >= end:
            return st
        time.sleep(0.05)


def result(job: str, wait_seconds: float = 0.0) -> dict:
    """Records, values (handles) and summary of a finished job, or its partial result so far."""
    if wait_seconds:
        wait(job, wait_seconds)
    path = _job_path(job)
    st = status(job)
    res = _read_json(os.path.join(path, "result.json"))
    if res is None:
        res = {"job": st["job"], "partial": True, "values": _read_json(os.path.join(path, "values.json"), [])}
    res["state"] = st.get("state")
    return res


def list_jobs(limit: int = 50) -> list:
    root = jobs_dir()
    ids = sorted((int(d) for d in os.listdir(root) if d.isdigit()), reverse=True)[:limit]
    out = []
    for n in ids:
        st = status(f"job:{n}")
        spec = _read_json(os.path.join(root, str(n), "spec.json"), {}) or {}
        out.append({"job": f"job:{n}", "state": st.get("state"), "done": st.get("done"), "total": st.get("total"),
                    "name": spec.get("name"), "submitted": spec.get("submitted")})
    return out


# ---------------------------------------------------------------- the worker

class _Worker:
    def __init__(self, path: str):
        self.path = path
        self.spec = _read_json(os.path.join(path, "spec.json"))
        self.job = self.spec["job"]
        self.lock = threading.Lock()
        self.control_lock = threading.Lock()
        evs = _read_events(path)
        self.seq = evs[-1]["seq"] if evs else -1
        st = _read_json(os.path.join(path, "state.json"), {}) or {}
        self.used = float(st.get("used_seconds") or 0.0)
        self.state = dict(st, state="running", pid=os.getpid(), resumable=False)
        self.control_offset = int(st.get("control_offset") or 0)   # commands sent before this worker started apply
        self.paused = threading.Event()
        self.resume_event = threading.Event()
        self.stop = threading.Event()
        self.controller = None
        self.abort_reason = None
        self.alerted = set()
        self.durations = []
        self.statement_started = None
        self.statement_index = None
        self.stall_limit = 300.0
        self.last_ck = None
        self.last_ck_cost = 0.0
        self.ck_pending = None

    # -- files
    def emit(self, type_: str, **data):
        with self.lock:
            self.seq += 1
            ev = {"job": self.job, "seq": self.seq, "type": type_, "time": _now(), **data}
            with open(os.path.join(self.path, "events.jsonl"), "a") as fh:
                fh.write(json.dumps(ev, default=str) + "\n")
        return ev

    def save_state(self, **changes):
        with self.lock:
            self.state.update(changes)
            self.state["used_seconds"] = round(self.used, 3)
            self.state["updated"] = _now()
            _write_json(os.path.join(self.path, "state.json"), self.state)

    def alert(self, kind: str, key=None, **data):
        k = (kind, key)
        if k in self.alerted:
            return
        self.alerted.add(k)
        self.emit("alert", alert=kind, **data)
        with self.lock:
            self.state.setdefault("alerts", []).append(kind)

    # -- budget
    def budget(self):
        b = self.spec["budget"]
        return b.get("seconds"), b.get("memory")

    def read_control(self):
        with self.control_lock:
            self._read_control()

    def _read_control(self):
        p = os.path.join(self.path, "control.jsonl")
        with open(p) as fh:
            fh.seek(self.control_offset)
            chunk = fh.read()
            if not chunk:
                return
            self.control_offset = fh.tell()
        self.save_state(control_offset=self.control_offset)
        for line in chunk.splitlines():
            try:
                cmd = json.loads(line)
            except json.JSONDecodeError:
                continue
            self.apply(cmd)

    def apply(self, cmd):
        from . import script
        op = cmd.get("op")
        if op == "pause":
            self.paused.set()
            self.resume_event.clear()
            script.pause(True)
            self.save_state(state="paused", reason="requested")
            self.emit("state", state="paused", reason="requested",
                      note="takes effect at the next statement or user-function call")
        elif op == "resume":
            self.paused.clear()
            script.pause(False)
            self.resume_event.set()
            self.save_state(state="running", reason=None)
            self.emit("state", state="running", reason="resumed")
        elif op == "cancel":
            self.abort_reason = "cancelled"
            self.stop.set()
            self.paused.clear()
            script.pause(False)
            self.resume_event.set()
            if self.controller is not None:
                self.controller.abort()
        elif op == "extend":
            b = self.spec["budget"]
            if cmd.get("seconds") is not None:
                b["seconds"] = (b.get("seconds") or self.used) + float(cmd["seconds"])
            if cmd.get("memory") is not None:
                b["memory"] = (b.get("memory") or 0) + int(cmd["memory"])
            _write_json(os.path.join(self.path, "spec.json"), self.spec)
            self.alerted = {a for a in self.alerted if a[0] not in ("budget_80", "projected_overrun")}
            self.emit("state", state=self.state.get("state"), reason="budget_extended", budget=dict(b))
            self.save_state(budget=dict(b))

    def where(self):
        frame = sys._current_frames().get(threading.main_thread().ident)
        lib = []
        while frame is not None and len(lib) < 6:
            fn = frame.f_code.co_filename
            if "/wolfsymb/" in fn and not fn.endswith(("jobs.py", "script.py", "threading.py")):
                mod = fn.rsplit("/wolfsymb/", 1)[1][:-3].replace("/", ".")
                lib.append(f"{mod}.{frame.f_code.co_name}:{frame.f_lineno}")
            frame = frame.f_back
        return list(reversed(lib))

    def watchdog(self):
        from . import _core, api
        last = time.monotonic()
        tick = 0
        while not self.stop.wait(0.1):
            now = time.monotonic()
            if not self.paused.is_set() and self.statement_started is not None:
                self.used += now - last
            last = now
            try:
                self.read_control()
            except OSError:
                pass
            seconds, memory = self.budget()
            rss = api.resident_memory()
            if seconds:
                if self.used >= 0.8 * seconds:
                    self.alert("budget_80", "time", resource="time", used=round(self.used, 1), budget=seconds)
                if self.used >= seconds and self.controller is not None and self.abort_reason is None:
                    self.abort_reason = "budget_time"
                    self.controller.abort()
            if memory and rss > 0:
                if rss >= 0.8 * memory:
                    self.alert("budget_80", "memory", resource="memory", rss_mb=round(rss / 1e6), budget_mb=round(memory / 1e6))
                if rss >= 0.95 * memory:
                    self.alert("memory_pressure", self.statement_index, rss_mb=round(rss / 1e6))
                if rss >= memory and self.controller is not None and self.abort_reason is None:
                    self.abort_reason = "budget_memory"
                    self.controller.abort()
            if self.statement_started is not None and not self.paused.is_set():
                el = now - self.statement_started
                limit = self.spec.get("stall_seconds") or self.stall_limit
                if limit and el > limit:
                    self.alert("stall", self.statement_index, statement=self.statement_index, seconds=round(el, 1),
                               note="no statement completed for longer than expected")
            tick += 1
            if tick % 10 == 0 or self.statement_started is None:
                k = _core.progress()
                kernel = {x: k[x] for x in ("op", "unit", "done", "total", "partial")} if k["active"] else None
                self.save_state(rss_mb=round(rss / 1e6, 1) if rss > 0 else None, kernel=kernel,
                                where=self.where() if self.statement_started is not None else None)

    # -- run
    def checkpoint(self, it, next_index, values):
        import pickle
        state = {k: getattr(it, k) for k in ("env", "assumed", "generators", "index_ranges", "default_range",
                                             "defined_at") if hasattr(it, k)}
        state = {k: (dict(v) if isinstance(v, dict) else v) for k, v in state.items()}
        try:
            data = pickle.dumps({"format": "wolfsymb-job/1", "engine": _engine(), "next": next_index,
                                 "used_seconds": self.used, "state": state, "values": values},
                                protocol=pickle.HIGHEST_PROTOCOL)
        except Exception as ex:      # noqa: BLE001 - an unpicklable binding: say so, keep running
            self.alert("checkpoint_failed", next_index, message=str(ex)[:200])
            return None
        p = os.path.join(self.path, "checkpoint.pkl")
        with open(p + ".tmp", "wb") as fh:
            fh.write(data)
        os.replace(p + ".tmp", p)
        _write_json(os.path.join(self.path, "values.json"), values)
        ck = {"next": next_index, "bytes": len(data), "time": _now()}
        self.save_state(checkpoint=ck)
        return ck

    def maybe_checkpoint(self, it, next_index, values, elapsed, last=False, force=False):
        """A checkpoint after the first statement, after any statement of 1 s or more, at the end and before a
        pause; otherwise only while checkpoints cost at most 5% of the time since the last one (a binding of many
        GB is not pickled after every short statement). The value records are written after every statement."""
        now = time.monotonic()
        due = (force or last or self.last_ck is None or elapsed >= 1.0 or
               now - self.last_ck >= 20 * self.last_ck_cost)
        if not due:
            _write_json(os.path.join(self.path, "values.json"), values)
            self.ck_pending = (next_index, values)
            return None
        t = time.monotonic()
        ck = self.checkpoint(it, next_index, values)
        self.last_ck, self.last_ck_cost = time.monotonic(), time.monotonic() - t
        self.ck_pending = None
        return ck

    def restore(self, it):
        import pickle
        p = os.path.join(self.path, "checkpoint.pkl")
        if not os.path.exists(p):
            return 0, []
        with open(p, "rb") as fh:
            ck = pickle.load(fh)
        for k, v in ck["state"].items():
            if isinstance(v, dict) and isinstance(getattr(it, k, None), dict):
                getattr(it, k).clear()
                getattr(it, k).update(v)
            else:
                setattr(it, k, v)
        self.used = float(ck.get("used_seconds") or self.used)
        return int(ck["next"]), list(ck.get("values") or [])

    def run(self):
        from . import _core, api, script
        from .errors import OperationAborted, error_payload
        from .script import Interpreter, _statements
        stmts = list(_statements(self.spec["script"]))
        n = len(stmts)
        out = io.StringIO()
        it = Interpreter(out, keep_going=True, strict=self.spec.get("strict", False))
        it.records = []
        start, values = self.restore(it)      # the checkpoint holds the value records too (one atomic file)
        hist = _timings()
        self.save_state(state="running", done=start, total=n, reason=None)
        if start == 0 and self.seq < 0:
            self.emit("plan", phases=[f"[{line}] {s[:80]}" for line, s in stmts], statements=n,
                      estimate=estimate(self.spec["script"]), budget=self.spec["budget"],
                      on_budget=self.spec["on_budget"])
        else:
            self.emit("resumed", next=start, of=n)
        threading.Thread(target=self.watchdog, name="wolfsymb-job-watchdog", daemon=True).start()
        failed = 0
        k = start
        final = None
        while k < n:
            line, stmt = stmts[k]
            self.read_control()
            if self.stop.is_set():
                final = "cancelled"
                break
            if self.paused.is_set() and self.ck_pending is not None:
                self.maybe_checkpoint(it, *self.ck_pending, 0.0, force=True)
            while self.paused.is_set() and not self.stop.is_set():
                self.resume_event.wait(0.2)
            past = hist.get(_statement_key(stmt))
            self.stall_limit = 3 * max(r["seconds"] for r in past) + 5 if past else 300.0
            self.statement_index = k
            self.statement_started = time.monotonic()
            self.save_state(statement={"index": k, "line": line, "text": stmt[:300]})
            self.controller = api.AbortController()
            t0 = time.monotonic()
            nrec = len(it.records)
            aborted = None
            try:
                with contextlib.redirect_stdout(io.StringIO()), api.abort_scope(self.controller):
                    it.run(stmt, "<job>")
            except OperationAborted:
                aborted = self.abort_reason or "aborted"
            except BaseException as ex:  # noqa: BLE001 - a worker never dies on a statement
                if isinstance(ex, (SystemExit, GeneratorExit)):
                    raise
                aborted = None
                it.records.append({"line": line, "statement": stmt, "ok": False, "error": error_payload(ex)})
            elapsed = time.monotonic() - t0
            self.statement_started = None
            self.controller = None
            if aborted is None and len(it.records) > nrec and any(
                    r.get("error", {}).get("code") in ("E_ABORTED", "E_TIME_BUDGET", "E_MEMORY_BUDGET")
                    for r in it.records[nrec:]) and self.abort_reason:
                aborted = self.abort_reason
            if aborted:
                del it.records[nrec:]
                self.abort_reason = None
                if aborted == "cancelled":
                    final = "cancelled"
                    break
                resource = "time" if aborted == "budget_time" else "memory"
                self.alert("budget_exhausted", (k, resource), resource=resource, statement=k)
                if self.spec["on_budget"] == "fail":
                    final = "budget_exhausted"
                    break
                self.paused.set()
                self.resume_event.clear()
                self.save_state(state="paused", reason="budget", resource=resource)
                self.emit("state", state="paused", reason="budget", resource=resource, statement=k,
                          note="extend_budget, then resume: the statement runs again")
                continue                                  # the loop waits, then reruns statement k
            rec = it.records[-1] if len(it.records) > nrec else {"line": line, "statement": stmt, "ok": True}
            rec = dict(rec, line=line)
            v = it.env.get("previousResult")
            entry = {"index": k, "line": line, "statement": stmt[:300], "ok": rec.get("ok", True),
                     "seconds": round(elapsed, 4), "output": str(rec.get("output", ""))[:500]}
            if rec.get("ok", True):
                from .session_channel import _text
                if v is not None and not entry["output"]:
                    entry["output"] = _text(v, 300)[0]
                h = store_handle(v) if isinstance(v, api.Expr) else None
                if h:
                    entry["handle"] = h
                    entry["terms"] = _core.term_count(v)
                m = re.match(r"\s*([A-Za-z][A-Za-z0-9]*)\s*:?=", stmt)
                if m:
                    entry["name"] = m.group(1)
                _record_timing(stmt, elapsed, (api.resident_memory() or 0) / 1e6)
            else:
                failed += 1
                err = dict(rec.get("error") or {})
                if isinstance(err.get("where"), dict):          # lines of the job's script, not of the statement
                    w = dict(err["where"])
                    w["line"] = line + int(w.get("line") or 1) - 1
                    w["file"] = self.spec.get("name") or "<job>"
                    err["where"] = w
                entry["error"] = err
                self.emit("statement_failed", index=k, line=line, error=rec.get("error"))
            values.append(entry)
            self.durations.append(elapsed)
            k += 1
            ck = self.maybe_checkpoint(it, k, values, elapsed, last=k == n)
            frac = k / n
            seconds, _ = self.budget()
            rem = n - k
            eta = None
            if rem and self.durations:
                eta = {"low": round(min(self.durations) * rem, 3), "high": round(max(self.durations) * rem * 1.5, 3),
                       "quality": "rough"}
                if seconds and eta["low"] > seconds - self.used:
                    self.alert("projected_overrun", None, eta=eta, remaining_budget=round(seconds - self.used, 1))
            self.save_state(done=k, statement=None, eta=eta)
            self.emit("progress", work={"unit": "statements", "done": k, "total": n}, fraction=round(frac, 4),
                      fraction_kind="estimated", eta=eta,
                      resources={"rss_mb": round((api.resident_memory() or 0) / 1e6, 1),
                                 "used_seconds": round(self.used, 3)})
            if ck:
                self.emit("checkpoint", next=k, bytes=ck["bytes"])
        if self.ck_pending is not None:                      # cancelled or out of budget: keep the work done
            self.maybe_checkpoint(it, *self.ck_pending, 0.0, force=True)
        if final is None:
            final = "failed" if failed else "succeeded"
        res = {"job": self.job, "state": final, "values": values, "failed": failed, "statements": n,
               "used_seconds": round(self.used, 3), "engine": _engine(), "partial": final != "succeeded" and final != "failed"}
        _write_json(os.path.join(self.path, "result.json"), res)
        self.stop.set()
        self.save_state(state=final, done=len(values) if final != "succeeded" else n, statement=None,
                        resumable=final in ("cancelled", "budget_exhausted"), kernel=None, where=None,
                        reason=final if final != "succeeded" else None)
        self.emit("done", state=final, statements=n, failed=failed, used_seconds=round(self.used, 3))
        script.pause(False)
        return 0


def run_worker(path: str) -> int:
    w = _Worker(path)
    signal.signal(signal.SIGTERM, lambda *a: (w.apply({"op": "cancel"})))
    try:
        return w.run()
    except BaseException as ex:  # noqa: BLE001 - leave a readable state behind
        from .errors import error_payload
        w.save_state(state="failed", reason="worker_error", error=error_payload(ex), resumable=True)
        w.emit("done", state="failed", error=error_payload(ex))
        raise


# ---------------------------------------------------------------- CLI: wolfsymb job ...

_USAGE = """wolfsymb job submit FILE.ws [--seconds S] [--memory 8GB] [--on-budget pause|fail] [--key K] [--confirm]
wolfsymb job status|peek|pause|resume|cancel|result JOB
wolfsymb job events JOB [--since N] [--mode stream|milestones|digest]
wolfsymb job extend JOB [--seconds S] [--memory 4GB]
wolfsymb job wait JOB [--seconds S]
wolfsymb job list
wolfsymb job estimate FILE.ws
wolfsymb job handoff JOB [--format json|ws|md]
Output is JSON."""


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv or argv[0] in ("-h", "--help", "help"):
        print(_USAGE)
        return 0
    cmd, rest = argv[0], argv[1:]
    opts, pos = {}, []
    i = 0
    while i < len(rest):
        a = rest[i]
        if a.startswith("--"):
            key = a[2:].replace("-", "_")
            if key in ("confirm",):
                opts[key] = True
            else:
                opts[key] = rest[i + 1] if i + 1 < len(rest) else ""
                i += 1
        else:
            pos.append(a)
        i += 1
    from .errors import error_payload
    try:
        if cmd == "submit":
            text = open(pos[0]).read() if pos and os.path.exists(pos[0]) else (pos[0] if pos else sys.stdin.read())
            budget = {"seconds": float(opts["seconds"]) if "seconds" in opts else None, "memory": opts.get("memory")}
            out = submit(text, budget=budget, on_budget=opts.get("on_budget", "pause"),
                         idempotency_key=opts.get("key"), confirm=bool(opts.get("confirm")), name=pos[0] if pos else None)
        elif cmd == "estimate":
            out = estimate(open(pos[0]).read() if os.path.exists(pos[0]) else pos[0])
        elif cmd == "list":
            out = list_jobs()
        elif cmd in ("status", "peek", "pause", "resume", "cancel"):
            out = globals()[cmd](pos[0])
        elif cmd == "result":
            out = result(pos[0], float(opts.get("wait", 0)))
        elif cmd == "wait":
            out = wait(pos[0], float(opts.get("seconds", 60)))
        elif cmd == "events":
            out = events(pos[0], int(opts.get("since", -1)), opts.get("mode", "milestones"))
        elif cmd == "extend":
            out = extend_budget(pos[0], float(opts["seconds"]) if "seconds" in opts else None, opts.get("memory"))
        elif cmd == "handoff":
            from .guardrails import handoff
            fmt = opts.get("format", "json")
            out = handoff(pos[0], format=fmt)
            if fmt != "json":
                print(out)
                return 0
        else:
            print(_USAGE, file=sys.stderr)
            return 2
    except Exception as ex:  # noqa: BLE001
        print(json.dumps({"ok": False, "error": error_payload(ex)}, default=str))
        return 1
    print(json.dumps(out, indent=1, default=str))
    return 0
