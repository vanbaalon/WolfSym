"""The agent interface (plan H5, docs/plan-help.md §5): API index, llms.txt digest and an MCP tool server.

    wolfsymb describe-api [--json] [-o FILE]   every function with spec, JSON Schema, examples, errors
    wolfsymb digest [-o FILE]                  compact llms.txt-style listing (under 40 KB)
    wolfsymb mcp                               Model Context Protocol server on stdio

The MCP server speaks JSON-RPC 2.0, one JSON message per line, with the tools ``search``, ``spec``, ``run``,
``check`` and ``explain``. It needs no third-party package. Every tool result carries a text rendering and
``structuredContent``; failures are results with ``isError`` true and an error payload, never exceptions.
"""

from __future__ import annotations

import contextlib
import fnmatch
import inspect
import io
import json
import re
import sys

__all__ = ["describe_api", "digest", "serve", "main", "TOOLS", "DIGEST_LIMIT"]

DIGEST_LIMIT = 40_000
PROTOCOL_VERSION = "2025-06-18"
_SUPPORTED_VERSIONS = ("2025-06-18", "2025-03-26", "2024-11-05")


def _version() -> str:
    from . import reference
    v = reference.help_index().get("version")
    if v:
        return v
    try:
        from importlib.metadata import version
        return version("wolfsymb")
    except Exception:
        return ""


# ------------------------------------------------------------------ the API index

_JSON_TYPES = {"str": "string", "int": "integer", "float": "number", "bool": "boolean", "list": "array",
               "dict": "object", "tuple": "array", "Fraction": "number", "Expr": "expression"}


def _schema_of_annotation(ann) -> dict:
    if ann is inspect.Parameter.empty:
        return {}
    text = ann if isinstance(ann, str) else getattr(ann, "__name__", str(ann))
    types = []
    for part in re.split(r"\s*\|\s*", text):
        part = part.strip().strip("'\"")
        base = re.split(r"[\[\(]", part)[0]
        if base == "None":
            types.append("null")
        elif base in _JSON_TYPES:
            types.append(_JSON_TYPES[base])
        else:
            return {"description": f"Python type {text}"}
    types = list(dict.fromkeys(types))
    if "expression" in types:
        return {"description": "an expression (Expr), a string to parse, or a number"}
    return {"type": types[0] if len(types) == 1 else types}


def _resolve(impl: str):
    parts = impl.split(".")
    import importlib
    for i in range(len(parts), 0, -1):
        try:
            obj = importlib.import_module(".".join(parts[:i]))
        except Exception:
            continue
        try:
            for p in parts[i:]:
                obj = getattr(obj, p)
        except AttributeError:
            return None
        return obj
    return None


def _json_default(v):
    if v is None or isinstance(v, (bool, int, float, str)):
        return v
    return repr(v)


def _parameters(rec: dict, python_obj) -> dict:
    """JSON Schema of the call: positional parameters from the Python signature (required when without a
    default), documented options from the record (with their text)."""
    props, required = {}, []
    if python_obj is not None and callable(python_obj):
        try:
            sig = inspect.signature(python_obj)
        except (TypeError, ValueError):
            sig = None
        if sig is not None:
            for p in sig.parameters.values():
                if p.kind in (p.VAR_POSITIONAL, p.VAR_KEYWORD):
                    props["*" + p.name if p.kind == p.VAR_POSITIONAL else "**" + p.name] = {"description": "variadic"}
                    continue
                s = _schema_of_annotation(p.annotation)
                if p.default is p.empty:
                    required.append(p.name)
                else:
                    s["default"] = _json_default(p.default)
                props[p.name] = s
    for key, doc in (rec.get("args") or {}).items():
        props.setdefault(key, {})["description"] = doc if isinstance(doc, str) else json.dumps(doc)
    for key, o in (rec.get("options") or {}).items():
        s = props.setdefault(key, {})
        if o.get("type") and "type" not in s:
            t = str(o["type"])
            s.update(_schema_of_annotation(t) if t.split("[")[0] in _JSON_TYPES else {})
        if "default" in o:
            s["default"] = _json_default(o["default"])
        s["description"] = o.get("doc", "")
        s["x-option"] = True
    out = {"type": "object", "properties": props}
    if required:
        out["required"] = required
    return out


def _surfaces(name: str, rec: dict, exported: set, builtins: set) -> list:
    out = []
    if name in exported or rec.get("impl", "").startswith("wolfsymb.") and rec["impl"].count(".") == 1 and rec["impl"][9:] in exported:
        out.append("python")
    if name in builtins:
        out.append("script")
    if not out:
        out.append("script" if rec.get("category", "").startswith("script") else "python")
    return out


def describe_api() -> dict:
    """The machine-readable index (schema ``wolfsymb-api/1``): functions with usage, JSON Schema, examples, error
    codes; the script builtins; the error and message registries; the introspection functions."""
    import wolfsymb
    from . import reference, diagnostics, messages, script
    ix = reference.help_index()
    exported = set(getattr(wolfsymb, "__all__", ()))
    builtins = set(script.BUILTINS) | set(script.SPECIAL)
    functions = {}
    for name, rec in ix["functions"].items():
        obj = getattr(wolfsymb, name, None) if name in exported else None
        if obj is None and rec.get("impl"):
            obj = _resolve(rec["impl"])
        functions[name] = {
            "summary": rec.get("summary", ""),
            "category": rec.get("category", ""),
            "surfaces": _surfaces(name, rec, exported, builtins),
            "usage": [{"call": c, "description": d} for c, d in rec.get("usage", [])],
            "parameters": _parameters(rec, obj),
            "returns": rec.get("returns", ""),
            "errors": rec.get("errors") or {},
            "examples": [dict(ex, section=sec) for sec, exs in (rec.get("examples") or {}).items()
                         for ex in exs if "code" in ex],
            "aliases": rec.get("aliases", []),
            "related": rec.get("related", []),
            "status": rec.get("status", "implemented"),
            "trust": rec.get("trust", ""),
            "numerics": rec.get("numerics"),
            "details": rec.get("details", []),
            "conventions": rec.get("conventions", []),
        }
    script_names = {}
    for n in sorted(builtins):
        r = reference.help_record(n)
        script_names[n] = r["name"] if r else None
    errors = {}
    for code, info in diagnostics.ERRORS.items():
        cls = diagnostics._class_of(code)
        errors[code] = dict(info, **{"class": cls.__name__ if cls else None})
    msgs = {code: {"meaning": m, "mathematica_tags": list(tags)} for code, (m, tags) in messages.MESSAGES.items()}
    return {
        "schema": "wolfsymb-api/1",
        "version": _version(),
        "functions": functions,
        "guides": {k: {"title": g["title"], "summary": g["summary"], "functions": [n for _, items in g["sections"] for n in items]}
                   for k, g in ix.get("guides", {}).items()},
        "script": script_names,
        "errors": errors,
        "messages": msgs,
        "introspection": [n for n in ("describe", "stats", "poly_info", "domain_info") if n in exported],
        "error_payload": {"fields": ["code", "class", "message", "where", "hint", "did_you_mean", "doc", "data"]},
    }


# ------------------------------------------------------------------ the digest (llms.txt)

def _first_sentence(text: str, limit: int) -> str:
    text = " ".join(text.split())
    m = re.match(r"(.+?[.;:])(\s|$)", text)
    s = m.group(1).rstrip(".;:") if m else text
    return s if len(s) <= limit else s[:limit - 1].rstrip() + "…"


def digest(limit: int = DIGEST_LIMIT) -> str:
    """An llms.txt-style listing: what WolfSymb is, how to get full cards, then one line per function
    (``signature — summary``) grouped by guide. Always shorter than ``limit`` bytes."""
    from . import reference
    ix = reference.help_index()
    fns = ix["functions"]
    head = [
        "# WolfSymb",
        "",
        "> WolfSymb is an exact, deterministic symbolic kernel for theoretical physics (C++ core with FLINT, "
        "Python package `wolfsymb`) with a scripting language (`.ws`, statements like `integrate(x*sin(x), x)`). "
        "Results are exact (rationals, algebraic numbers, special functions); numerics are opt-in and report error bounds.",
        "",
        "Get more detail on demand:",
        "- `wolfsymb help NAME --json` : the full record of one function (usage, options, examples, errors). `wolfsymb help '*pattern*'` lists names.",
        "- `wolfsymb describe-api` : the whole machine-readable index (schema wolfsymb-api/1) with JSON Schema per function.",
        "- `wolfsymb mcp` : MCP server (stdio) with tools search, spec, run, check, explain.",
        "- `wolfsymb explain E_CODE` : what an error code means; errors carry did_you_mean and hint fields.",
        "- Inspect values without printing them whole: describe, stats, poly_info, domain_info.",
        "",
    ]
    placed, groups = set(), []
    for key, g in ix.get("guides", {}).items():
        items = [n for _, names in g["sections"] for n in names if n in fns and n not in placed]
        placed.update(items)
        if items:
            groups.append((g["title"], items))
    rest = [n for n in fns if n not in placed]
    if rest:
        groups.append(("Other", rest))

    def build(sig_max, sum_max):
        lines = list(head)
        for title, items in groups:
            lines += [f"## {title}", ""]
            for n in items:
                r = fns[n]
                sig = r["usage"][0][0] if r.get("usage") else n
                summary = r.get("summary") or (r["usage"][0][1] if r.get("usage") else "")
                lines.append(f"- {_first_sentence(sig, sig_max)} — {_first_sentence(summary, sum_max)}")
            lines.append("")
        return "\n".join(lines).rstrip() + "\n"

    for sig_max, sum_max in ((60, 110), (50, 90), (40, 70), (32, 50), (24, 30)):
        text = build(sig_max, sum_max)
        if len(text.encode()) < limit:
            return text
    return text.encode()[:limit - 1].decode(errors="ignore")


# ------------------------------------------------------------------ the tools

def _text(payload) -> str:
    return json.dumps(payload, ensure_ascii=False, indent=1, default=str)


def _error_result(code: str, message: str, **extra) -> dict:
    payload = {"code": code, "message": message, "did_you_mean": [], "hint": None, **extra}
    return {"content": [{"type": "text", "text": f"{code}: {message}"}], "structuredContent": {"error": payload}, "isError": True}


def _ok(payload, text: str | None = None) -> dict:
    return {"content": [{"type": "text", "text": text if text is not None else _text(payload)}],
            "structuredContent": payload, "isError": False}


def _tool_search(args: dict) -> dict:
    from . import reference
    query = str(args.get("query", "")).strip()
    limit = int(args.get("limit") or 10)
    if not query:
        return _error_result("E_USAGE", "search needs a non-empty 'query'")
    if any(c in query for c in "*?"):
        found = [(n, (reference.help_record(n) or {}).get("summary", "")) for n in reference.names(query)[:limit * 5]]
    else:
        found = reference.search(query, limit)
        if not found:                                  # a single exact or aliased name
            r = reference.help_record(query)
            if r:
                found = [(r["name"], r.get("summary", ""))]
    results = [{"name": n, "summary": s, "usage": [c for c, _ in (reference.help_record(n) or {}).get("usage", [])][:2]}
               for n, s in found]
    text = "\n".join(f"{x['name']}: {x['summary']}" for x in results) or f"no match for '{query}'"
    return _ok({"query": query, "results": results}, text)


def _tool_spec(args: dict) -> dict:
    from . import reference
    name = str(args.get("name", "")).strip()
    rec = reference.help_record(name) if name else None
    if rec is None:
        near = reference._close(name) if name else []
        r = _error_result("E_UNKNOWN_FUNCTION", f"no function named '{name}'" + (f"; did you mean {', '.join(near)}?" if near else ""),
                          did_you_mean=near, hint="use the search tool to find names")
        return r
    api = describe_api_function(rec["name"])
    payload = {"name": rec["name"], "record": rec, "parameters": api["parameters"], "surfaces": api["surfaces"]}
    return _ok(payload, reference.full_text(rec))


_API_CACHE: dict = {}


def describe_api_function(name: str) -> dict:
    if "api" not in _API_CACHE:
        _API_CACHE["api"] = describe_api()
    return _API_CACHE["api"]["functions"][name]


def _tool_run(args: dict) -> dict:
    from . import api as wapi
    from .errors import error_payload
    from .script import Interpreter
    text = args.get("script")
    if not isinstance(text, str) or not text.strip():
        return _error_result("E_USAGE", "run needs a non-empty string 'script'")
    try:
        seconds = float(args.get("seconds") or 30)
    except (TypeError, ValueError):
        seconds = 30.0
    seconds = min(max(seconds, 1e-9), 600.0)
    out, captured = io.StringIO(), io.StringIO()
    records, fatal = [], None
    it = None
    try:
        it = Interpreter(out, keep_going=True, strict=bool(args.get("strict")))
        it.records = []
        # The time limit is checked by the kernel; a watchdog also aborts at the interpreter's own
        # checkpoints (statements, calls) shortly after it, for loops written in scripts.
        import threading
        controller = wapi.AbortController()
        watchdog = threading.Timer(seconds + 0.5, controller.abort)
        watchdog.daemon = True
        watchdog.start()
        try:
            with contextlib.redirect_stdout(captured), wapi.abort_scope(controller), wapi.time_limit(seconds):
                it.run(text, "<mcp>")
        finally:
            watchdog.cancel()
    except BaseException as ex:                        # nothing may escape: report as a payload
        if isinstance(ex, (SystemExit, GeneratorExit)):
            raise
        fatal = error_payload(ex)
    if it is not None:
        records = it.records or []
    failed = [r for r in records if not r.get("ok", True)]
    summary = {"statements": len(records), "failed": len(failed), "seconds": round(getattr(it, "elapsed", 0.0) or 0.0, 3),
               "time_limit": seconds, "ok": not failed and fatal is None}
    if it is not None:
        summary["checks_passed"] = it.passed
        summary["checks_failed"] = len(it.failed)
    payload = {"records": records, "summary": summary, "stdout": out.getvalue() + captured.getvalue()}
    if fatal is not None:
        payload["error"] = fatal
    lines = []
    for r in records:
        lines.append(f"[{r['line']}] {r['statement']}")
        if r.get("ok", True):
            lines.append(f"  = {r.get('output', '')}")
        else:
            e = r.get("error", {})
            dm = f" (did you mean {', '.join(e['did_you_mean'])}?)" if e.get("did_you_mean") else ""
            lines.append(f"  ! {e.get('code')}: {e.get('message')}{dm}")
    if fatal:
        lines.append(f"! {fatal['code']}: {fatal['message']}")
    result = _ok(payload, "\n".join(lines) or "(no statements)")
    result["isError"] = not summary["ok"]
    return result


def _expression_info(expression: str) -> dict:
    import wolfsymb
    if expression.strip().startswith("ex:"):              # a stored value (C6): no re-evaluation
        from .jobs import value_of
        e = value_of(expression.strip())
    else:
        e = wolfsymb.parse(expression)
    info = wolfsymb.describe(e)
    info.pop("context", None)
    return info


def _tool_check(args: dict) -> dict:
    from .errors import error_payload
    script_text, expression = args.get("script"), args.get("expression")
    if (script_text is None) == (expression is None):
        return _error_result("E_USAGE", "check takes exactly one of 'script' or 'expression'")
    if script_text is not None:
        from .script import check_text
        try:
            diags = check_text(str(script_text), "<mcp>")
        except BaseException as ex:
            if isinstance(ex, (SystemExit, GeneratorExit)):
                raise
            return _error_result("E_CHECK", str(ex), error=error_payload(ex))
        errors = [d for d in diags if d.get("severity") == "error"]
        text = "\n".join(f"{d['line']}:{d['column']}: {d['severity']} {d['code']}: {d['message']}" for d in diags) or "no problems found"
        r = _ok({"diagnostics": diags, "ok": not errors}, text)
        r["isError"] = bool(errors)
        return r
    try:
        info = _expression_info(str(expression))
    except BaseException as ex:
        if isinstance(ex, (SystemExit, GeneratorExit)):
            raise
        p = error_payload(ex)
        return {"content": [{"type": "text", "text": f"{p['code']}: {p['message']}"}], "structuredContent": {"error": p}, "isError": True}
    return _ok({"expression": expression, "describe": info})


def _tool_explain(args: dict) -> dict:
    from . import diagnostics, messages
    code = str(args.get("code", "")).strip()
    if not code:
        return _error_result("E_USAGE", "explain needs a 'code' such as E_ARITY, W_SPELL or General::spell1")
    try:
        text = diagnostics.explain_text(code)
    except KeyError as ex:
        known = list(diagnostics.ERRORS) + list(messages.MESSAGES)
        import difflib
        near = difflib.get_close_matches(code, known, n=3, cutoff=0.5)
        return _error_result("E_UNKNOWN_CODE", ex.args[0] if ex.args else f"unknown code '{code}'", did_you_mean=near)
    if code.startswith("W_") or "::" in code:
        c = messages.resolve(code)
        meaning, tags = messages.MESSAGES[c]
        entry = {"code": c, "kind": "message", "meaning": meaning, "mathematica_tags": list(tags)}
    else:
        cls = diagnostics._class_of(code)
        entry = dict(diagnostics.ERRORS[code], code=code, kind="error", **{"class": cls.__name__ if cls else None})
    return _ok({"text": text, "entry": entry}, text)


def _tool_session(args: dict) -> dict:
    """The side channel of running sessions (wolfsymb.session_channel)."""
    from . import session_channel as sc
    action = args.get("action", "list")
    if action == "list":
        rows = []
        for info in sc.list_sessions():
            try:
                st = sc.request(info["pid"], {"op": "stats"}, timeout=5).get("output") or {}
                w = sc.request(info["pid"], {"op": "where"}, timeout=5).get("output") if st.get("busy") else None
            except (OSError, TimeoutError, ValueError) as ex:
                st, w = {"error": str(ex)}, None
            rows.append({"pid": info["pid"], "started": info.get("started"), "cwd": info.get("cwd"), "stats": st,
                         "where": w})
        return _ok({"sessions": rows})
    sessions = [i["pid"] for i in sc.list_sessions()]
    pid = args.get("pid")
    if pid is None:
        if len(sessions) != 1:
            return _error_result("E_USAGE", f"give pid: running sessions are {sessions}")
        pid = sessions[0]
    if pid not in sessions:
        return _error_result("E_USAGE", f"no session {pid}; running: {sessions}")
    req = {k: v for k, v in args.items() if k not in ("action", "pid")}
    req["op"] = action
    ans = sc.request(int(pid), req)
    if not ans.get("ok"):
        e = ans.get("error") or {}
        return _error_result(e.get("code", "E_SESSION"), e.get("message", "failed"))
    return _ok(ans.get("output"))


def _tool_job(args: dict) -> dict:
    """Long-running jobs (wolfsymb.jobs): submit returns job:N at once; the job runs in its own process."""
    from . import jobs
    action = args.get("action", "list")
    job = args.get("job")
    need_job = action not in ("submit", "list", "estimate")
    if need_job and not job:
        return _error_result("E_USAGE", f"job action {action!r} needs 'job' (job:N)")
    if action == "submit":
        budget = {k: args[k] for k in ("seconds", "memory") if args.get(k) is not None}
        out = jobs.submit(args.get("script"), op=args.get("op"), args=args.get("args") or (), budget=budget,
                          on_budget=args.get("on_budget", "pause"), idempotency_key=args.get("idempotency_key"),
                          confirm=bool(args.get("confirm")), name=args.get("name"))
    elif action == "estimate":
        out = jobs.estimate(args.get("script") or "")
    elif action == "list":
        out = {"jobs": jobs.list_jobs(int(args.get("limit", 20)))}
    elif action == "status":
        out = jobs.status(job)
    elif action == "events":
        out = jobs.events(job, int(args.get("since", -1)), args.get("mode", "milestones"), int(args.get("max_events", 40)))
    elif action == "peek":
        out = jobs.peek(job)
    elif action in ("pause", "resume", "cancel"):
        out = getattr(jobs, action)(job)
    elif action == "extend":
        out = jobs.extend_budget(job, args.get("seconds"), args.get("memory"))
    elif action == "result":
        out = jobs.result(job, float(args.get("wait", 0)))
    elif action == "wait":
        out = jobs.wait(job, min(float(args.get("seconds", 30)), 300.0))
    elif action == "handoff":
        from .guardrails import handoff
        fmt = args.get("format", "json")
        out = handoff(job, fmt)
        if fmt != "json":
            return _ok({"text": out}, out)
    else:
        return _error_result("E_USAGE", f"unknown job action {action!r}")
    return _ok(out)


def _tool_handle(args: dict) -> dict:
    """Stored values by content-addressed handle (ex:...)."""
    from . import jobs
    action = args.get("action", "describe")
    h = args.get("handle")
    if action == "compare":
        return _ok(jobs.compare_handles(args["a"], args["b"], int(args.get("limit", 20))))
    if not h:
        return _error_result("E_USAGE", "handle actions need 'handle' (ex:...)")
    if action == "describe":
        return _ok(jobs.describe_handle(h))
    if action == "terms":
        return _ok(jobs.terms_handle(h, int(args.get("offset", 0)), int(args.get("limit", 20)),
                                     int(args.get("max_chars", 2000))))
    if action == "value":
        from .session_channel import _text
        text, cut, n = _text(jobs.value_of(h), int(args.get("max_chars", 4000)))
        return _ok({"text": text, "truncated": cut, "length": n}, text)
    return _error_result("E_USAGE", "handle action is describe, terms, value or compare")


def _tool_check_steps(args: dict) -> dict:
    from .guardrails import check_steps
    steps = args.get("steps")
    if not isinstance(steps, list) or len(steps) < 2:
        return _error_result("E_USAGE", "check_steps needs 'steps': a list of at least two expressions")
    r = check_steps(steps, method=args.get("method", "auto"))
    f = r["first_failure"]
    text = ("every step follows (certified)" if r["ok"] else
            f"step {f['from']} -> {f['to']}: " + ("not equal, witness " + str(f.get("witness")) +
                                                (f"; {f['hint']}" if f.get("hint") else "")
                                                if f["equal"] is False else "undecided"))
    out = _ok(r, text)
    out["isError"] = False
    return out


def _tool_lint(args: dict) -> dict:
    from .guardrails import lint
    r = lint(str(args.get("script", "")))
    text = "\n".join(f"{d.get('line')}: {d['severity']} {d['code']}: {d['message']}" for d in r["diagnostics"]) or "no problems found"
    return _ok(r, text)


TOOLS = {
    "search": {
        "description": "Find WolfSymb functions. 'query' is plain words (\"elliptic integral\", \"partial fractions\") ranked by "
                       "relevance, or a glob pattern (\"elliptic*\", \"*Bessel*\"). Mathematica names work. Returns names with "
                       "one-line summaries and usage forms. Next step: spec(name).",
        "inputSchema": {"type": "object", "properties": {
            "query": {"type": "string", "description": "words or a glob pattern"},
            "limit": {"type": "integer", "description": "maximum results (default 10)", "default": 10}},
            "required": ["query"]},
        "fn": _tool_search},
    "spec": {
        "description": "The full contract of one function: usage forms, details, options with defaults, returns, error codes, "
                       "conventions, runnable examples with real outputs, plus a JSON Schema of its parameters. Unknown names "
                       "return isError with did_you_mean.",
        "inputSchema": {"type": "object", "properties": {"name": {"type": "string", "description": "function name, alias or Mathematica name"}},
                        "required": ["name"]},
        "fn": _tool_spec},
    "run": {
        "description": "Run a WolfSymb script (one statement per line, e.g. 'integrate(x*sin(x), x)'; powers are written x^2, free names are symbols). "
                       "Every statement is executed even when one fails; you get per-statement records {line, statement, ok, "
                       "output, messages, error} and a summary. An error record has code, message, where, hint and did_you_mean; "
                       "fix the statement and run again, or call explain(code). State does not persist between calls.",
        "inputSchema": {"type": "object", "properties": {
            "script": {"type": "string", "description": "script text"},
            "seconds": {"type": "number", "description": "time limit in seconds (default 30, at most 600)", "default": 30},
            "strict": {"type": "boolean", "description": "treat name clashes as errors", "default": False}},
            "required": ["script"]},
        "fn": _tool_run},
    "check": {
        "description": "Static checks without running anything. Pass 'script' to get parse errors and likely typos (diagnostics "
                       "with line, column, code, did_you_mean), or 'expression' to parse one expression and get its kind, free "
                       "symbols, size and domain information (describe). Exactly one of the two.",
        "inputSchema": {"type": "object", "properties": {
            "script": {"type": "string", "description": "script text to check"},
            "expression": {"type": "string", "description": "one expression to describe"}},
            "oneOf": [{"required": ["script"]}, {"required": ["expression"]}]},
        "fn": _tool_check},
    "explain": {
        "description": "Explain an error or warning code (E_ARITY, E_UNKNOWN_FUNCTION, W_SPELL) or a Mathematica message tag "
                       "(General::spell1): meaning, typical causes and fixes.",
        "inputSchema": {"type": "object", "properties": {"code": {"type": "string", "description": "e.g. E_ARITY or General::spell1"}},
                        "required": ["code"]},
        "fn": _tool_explain},
    "session": {
        "description": "Work with a running WolfSymb session (the one behind the Mathematica package, even while its "
                       "Mathematica kernel is blocked in a long call). action: list (sessions, busy or idle, and where), "
                       "where (statement, user functions, operations, C++ call), stats, pause, resume, cancel (keeps the "
                       "session), profile (on: bool), monitor (status file), definitions, memo (name: computed arguments "
                       "and sizes), describe (expr: Mathematica text of a session value, summarised), terms (expr, "
                       "offset, limit: page through a sum or list), value (expr, max_chars), compare (a, b), eval (input: "
                       "Mathematica, beside the running call, sees its definitions), checkpoint (path), ops. pid may be "
                       "omitted when one session runs.",
        "inputSchema": {"type": "object", "properties": {
            "action": {"type": "string", "description": "list, where, stats, pause, resume, cancel, profile, monitor, "
                                                         "definitions, memo, describe, terms, value, compare, eval, "
                                                         "checkpoint, ops", "default": "list"},
            "pid": {"type": "integer", "description": "the session (wolfsymb mathematica-server process id)"},
            "expr": {"type": "string"}, "name": {"type": "string"}, "input": {"type": "string"},
            "a": {"type": "string"}, "b": {"type": "string"}, "path": {"type": "string"},
            "on": {"type": "boolean"}, "offset": {"type": "integer"}, "limit": {"type": "integer"},
            "max_chars": {"type": "integer"}, "seconds": {"type": "number"}}},
        "fn": _tool_session},
    "job": {
        "description": "Long computations as jobs that outlive this connection. action: submit (script text, or op + args; "
                       "seconds, memory such as '8GB', on_budget 'pause' or 'fail', idempotency_key, confirm) returns "
                       "job:N at once; status; events (since, mode milestones|stream|digest); peek (completed values "
                       "with handles, running statement, kernel progress); pause; resume (also restarts a crashed job "
                       "from its checkpoint); cancel; extend (seconds, memory); result (wait); wait (seconds); list; "
                       "estimate (script: time ranges, calibrated from past runs); handoff (format json|ws|md).",
        "inputSchema": {"type": "object", "properties": {
            "action": {"type": "string", "default": "list"}, "job": {"type": "string"},
            "script": {"type": "string"}, "op": {"type": "string"}, "args": {"type": "array", "items": {"type": "string"}},
            "seconds": {"type": "number"}, "memory": {"type": "string"}, "on_budget": {"type": "string"},
            "idempotency_key": {"type": "string"}, "confirm": {"type": "boolean"}, "since": {"type": "integer"},
            "mode": {"type": "string"}, "max_events": {"type": "integer"}, "wait": {"type": "number"},
            "format": {"type": "string"}, "limit": {"type": "integer"}, "name": {"type": "string"}}},
        "fn": _tool_job},
    "handle": {
        "description": "Values stored by jobs under content-addressed handles (ex:<digest>, any unique prefix of 8+ hex "
                       "digits). action: describe (type, size, terms, preview), terms (offset, limit: page through a "
                       "sum), value (max_chars), compare (a, b: terms only in either, and whether a - b is zero).",
        "inputSchema": {"type": "object", "properties": {
            "action": {"type": "string", "default": "describe"}, "handle": {"type": "string"},
            "a": {"type": "string"}, "b": {"type": "string"}, "offset": {"type": "integer"},
            "limit": {"type": "integer"}, "max_chars": {"type": "integer"}}},
        "fn": _tool_handle},
    "check_steps": {
        "description": "Check a derivation one equality at a time: each step must equal the previous one. Returns per-step "
                       "equal (true only when certified, false only with an exact witness point), and the first failing "
                       "step with its witness and a hint at the hidden assumption ('holds only when D = 4'). "
                       "method 'tensor' for declared tensor expressions.",
        "inputSchema": {"type": "object", "properties": {
            "steps": {"type": "array", "items": {"type": "string"}}, "method": {"type": "string", "default": "auto"}},
            "required": ["steps"]},
        "fn": _tool_check_steps},
    "lint": {
        "description": "Likely mistakes in a script before running it: parse errors, misspelt names, values assigned but "
                       "never used or overwritten unused, near-duplicate names, a numeric and a symbolic dimension "
                       "mixed, a convention left unset (γ5 scheme).",
        "inputSchema": {"type": "object", "properties": {"script": {"type": "string"}}, "required": ["script"]},
        "fn": _tool_lint},
}


def call_tool(name: str, arguments) -> dict:
    tool = TOOLS.get(name)
    if tool is None:
        import difflib
        return _error_result("E_UNKNOWN_TOOL", f"unknown tool '{name}'", did_you_mean=difflib.get_close_matches(name, list(TOOLS), n=3))
    if not isinstance(arguments, dict):
        arguments = {}
    try:
        return tool["fn"](arguments)
    except Exception as ex:                            # a tool never raises
        from .errors import error_payload
        p = error_payload(ex)
        return {"content": [{"type": "text", "text": f"{p['code']}: {p['message']}"}], "structuredContent": {"error": p}, "isError": True}


# ------------------------------------------------------------------ the MCP server (JSON-RPC 2.0 over lines)

def _tool_list() -> list:
    return [{"name": n, "description": t["description"], "inputSchema": t["inputSchema"]} for n, t in TOOLS.items()]


def handle(msg) -> dict | None:
    """One JSON-RPC message → the response (None for notifications)."""
    if not isinstance(msg, dict):
        return {"jsonrpc": "2.0", "id": None, "error": {"code": -32600, "message": "invalid request"}}
    method, mid, params = msg.get("method"), msg.get("id"), msg.get("params") or {}
    is_notification = "id" not in msg
    if not isinstance(method, str):
        return None if is_notification else {"jsonrpc": "2.0", "id": mid, "error": {"code": -32600, "message": "invalid request"}}
    try:
        if method == "initialize":
            asked = params.get("protocolVersion")
            version = asked if asked in _SUPPORTED_VERSIONS else PROTOCOL_VERSION
            result = {"protocolVersion": version, "capabilities": {"tools": {"listChanged": False}},
                      "serverInfo": {"name": "wolfsymb", "version": _version() or "0"},
                      "instructions": "WolfSymb exact symbolic kernel. Workflow: search -> spec -> run; on an error read "
                                      "did_you_mean/hint, call explain(code), fix and run again. check validates without running."}
        elif method == "ping":
            result = {}
        elif method == "tools/list":
            result = {"tools": _tool_list()}
        elif method == "tools/call":
            result = call_tool(params.get("name", ""), params.get("arguments"))
        elif method.startswith("notifications/") or is_notification:
            return None
        elif method in ("resources/list", "prompts/list"):
            result = {method.split("/")[0]: []}
        else:
            return {"jsonrpc": "2.0", "id": mid, "error": {"code": -32601, "message": f"method not found: {method}"}}
    except Exception as ex:
        if is_notification:
            return None
        return {"jsonrpc": "2.0", "id": mid, "error": {"code": -32603, "message": f"internal error: {ex}"}}
    if is_notification:
        return None
    return {"jsonrpc": "2.0", "id": mid, "result": result}


def serve(stdin=None, stdout=None) -> int:
    """Runs the MCP server until stdin closes: one JSON message per line in, one per line out."""
    stdin = sys.stdin if stdin is None else stdin
    stdout = sys.stdout if stdout is None else stdout
    for line in stdin:
        line = line.strip()
        if not line:
            continue
        try:
            msg = json.loads(line)
        except ValueError:
            reply = {"jsonrpc": "2.0", "id": None, "error": {"code": -32700, "message": "parse error"}}
        else:
            if isinstance(msg, list):                     # batches (older protocol versions)
                replies = [r for r in (handle(m) for m in msg) if r is not None]
                reply = replies or None
            else:
                reply = handle(msg)
        if reply is not None:
            stdout.write(json.dumps(reply, ensure_ascii=False) + "\n")
            stdout.flush()
    return 0


# ------------------------------------------------------------------ the CLI

def main(argv=None) -> int:
    """wolfsymb describe-api | digest | mcp"""
    argv = list(sys.argv[1:] if argv is None else argv)
    cmd, rest = (argv[0], argv[1:]) if argv else ("", [])
    if cmd == "mcp":
        return serve()
    if cmd not in ("describe-api", "digest"):
        print("usage: wolfsymb describe-api [--json] [-o FILE] | digest [-o FILE] | mcp", file=sys.stderr)
        return 2
    out = None
    if "-o" in rest:
        i = rest.index("-o")
        if i + 1 >= len(rest):
            print("-o needs a file name", file=sys.stderr)
            return 2
        out = rest[i + 1]
    text = digest() if cmd == "digest" else json.dumps(describe_api(), ensure_ascii=False, indent=1, default=str) + "\n"
    if out:
        with open(out, "w", encoding="utf-8") as fh:
            fh.write(text)
        print(f"wrote {out}", file=sys.stderr)
    else:
        sys.stdout.write(text)
    return 0
