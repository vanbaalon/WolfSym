"""Guardrails for agent-generated work (PLAN-V4 §9.7, §9.8; open-items plan C5).

    check_steps(["(x + 1)^2", "x^2 + 2*x + 1", "x*(x + 2) + 1"])     every step certified equal
    check_steps(["2*g*D - 4*g", "-2*g"])          first_failure: witness {D: -5, g: 6}, hint "holds only when D = 1"
    lint(script_text)                             likely mistakes before running (W_ codes)
    handoff("job:7")                              compact state for a new agent or a person; format="ws" replays it

check_steps compares consecutive steps with ``equivalent(..., evidence=True)``: True only with an exact decision
(certified), False only with an exact witness point, None (unknown) otherwise; it stops at the first step that does
not follow. For a failing step it looks for the hidden assumption: a symbol whose fixing at a small integer makes
the step hold ("the step holds only when D = 4"). Tensor expressions written with declared tensor heads can be
checked with ``method="tensor"`` (tensor.tensor_equal: certificates and witness arrays).
"""

from __future__ import annotations

import difflib
import re

__all__ = ["check_steps", "lint", "handoff", "SCRIPT_FUNCTIONS"]


def _expr(x):
    from . import api
    return x if isinstance(x, api.Expr) else api.parse(str(x))


def _hint(a, b) -> str | None:
    """A symbol that makes a − b vanish when fixed to a small integer (the step's hidden assumption)."""
    from . import api
    d = a - b
    syms = sorted(api.free_symbols(d), key=str)
    for s in syms:
        for v in (4, 3, 2, 1, 0, -1, 5, 6, 10, 11):
            try:
                r = api.equivalent(api.substitute(d, {s: api.number(v)}), api.number(0), evidence=True)
            except Exception:  # noqa: BLE001 - a pole at that value: try the next one
                continue
            if r["value"] is True:
                return f"the step holds only when {s} = {v}"
    return None


def check_steps(steps, method: str = "auto", seconds: float = 20.0) -> dict:
    """Check a derivation one equality at a time. Returns {"ok", "steps": [...], "first_failure"}; each step
    record has "from", "to", "equal" (True/False/None), "trust", "method" and, for False, "witness" and a
    "hint". ``ok`` is True only when every step is certified."""
    from . import api
    exprs = [_expr(s) for s in steps]
    out, first = [], None
    for i in range(len(exprs) - 1):
        a, b = exprs[i], exprs[i + 1]
        rec = {"from": i, "to": i + 1}
        if method == "tensor":
            from .tensor import tensor_equal
            r = tensor_equal(a, b)
            rec.update(equal=r["equal"], trust=r.get("trust", "certified" if r["equal"] is not None else None),
                       method="tensor_equal")
            if r["equal"] is False:
                rec["witness"] = r.get("witness")
            elif r["equal"] is None:
                rec["reason"] = r.get("reason")
        else:
            try:
                with api.time_limit(seconds):
                    r = api.equivalent(a, b, evidence=True)
            except Exception as ex:  # noqa: BLE001 - a budget or domain error: unknown, never a claim
                r = {"value": None, "trust": None, "method": f"undecided: {type(ex).__name__}"}
            v = r["value"] if r["value"] in (True, False) else None
            rec.update(equal=v, trust=r.get("trust") if v is not None else None, method=r.get("method"))
            if v is False:
                rec["witness"] = {str(k): str(x) for k, x in (r.get("witness") or {}).items()}
                h = _hint(a, b)
                if h:
                    rec["hint"] = h
        out.append(rec)
        if rec["equal"] is not True:
            first = rec
            break
    return {"ok": first is None, "steps": out, "first_failure": first, "checked": len(out),
            "of": max(len(exprs) - 1, 0)}


# ---------------------------------------------------------------- lint

_ASSIGN = re.compile(r"^\s*([A-Za-z][A-Za-z0-9]*)\s*(?:\[[^\]]*\])?\s*:?=(?!=)")
_NAME = re.compile(r"\b([A-Za-z][A-Za-z0-9]*)\b")
_STRING = re.compile(r'"(?:[^"\\]|\\.)*"')
_DIM = re.compile(r'"Dimension"\s*->\s*([A-Za-z][A-Za-z0-9]*|\d+)|\bdim\s*=\s*([A-Za-z][A-Za-z0-9]*|\d+)')


def lint(script: str) -> dict:
    """Warnings about likely mistakes in a script, without running it: the static check's diagnostics (parse
    errors, misspelt names) plus W_UNUSED (assigned, never used), W_NEAR_DUPLICATE (two assigned names one edit
    apart), W_REDEFINED (assigned twice before use), W_MIXED_DIMENSIONS (a numeric and a symbolic dimension in
    one script), W_CONVENTION_UNSET (a γ5 trace without a scheme)."""
    from .script import _statements, check_text
    diags = list(check_text(script, "<lint>"))
    stmts = list(_statements(script))
    assigned: dict[str, list[int]] = {}
    used: dict[str, list[int]] = {}
    for line, stmt in stmts:
        code = _STRING.sub('""', stmt.split("#", 1)[0])
        m = _ASSIGN.match(code)
        rhs = code[m.end():] if m else code
        if m:
            assigned.setdefault(m.group(1), []).append(line)
            args = code[len(m.group(1)):m.end()]
            for n in _NAME.findall(args):         # pattern variables of f[x_] := ... count as used
                used.setdefault(n, []).append(line)
        for n in _NAME.findall(rhs):
            used.setdefault(n, []).append(line)
    for name, lines in assigned.items():
        uses = used.get(name, [])
        if not uses and name != "previousResult":
            diags.append({"line": lines[-1], "column": 1, "severity": "warning", "code": "W_UNUSED",
                          "message": f"{name} is assigned but never used"})
        if len(lines) > 1:
            between = [u for u in uses if lines[0] < u <= lines[1]]
            if not between:
                diags.append({"line": lines[1], "column": 1, "severity": "warning", "code": "W_REDEFINED",
                              "message": f"{name} is assigned on line {lines[0]} and again on line {lines[1]} "
                                         "without being used in between"})
    names = sorted(assigned)
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            if len(a) >= 3 and len(b) >= 3 and _one_edit(a, b):
                diags.append({"line": assigned[b][0], "column": 1, "severity": "warning", "code": "W_NEAR_DUPLICATE",
                              "message": f"{a} and {b} differ by one letter: is one a typo for the other?"})
    dims = {"number": [], "symbol": []}
    for line, stmt in stmts:
        for m in _DIM.finditer(stmt):
            v = m.group(1) or m.group(2)
            dims["number" if v.isdigit() else "symbol"].append((line, v))
        if re.search(r"\bgammaTrace\s*\(", stmt) and re.search(r'"(5|g5|gamma5)"', stmt) and "Gamma5Scheme" not in stmt:
            diags.append({"line": line, "column": 1, "severity": "warning", "code": "W_CONVENTION_UNSET",
                          "message": "a trace with γ5 needs \"Gamma5Scheme\" -> \"NDR\" (or another scheme): "
                                     "without it the call stops with E_CONVENTION_REQUIRED"})
    if dims["number"] and dims["symbol"]:
        (ln, n), (ls, s) = dims["number"][0], dims["symbol"][0]
        diags.append({"line": max(ln, ls), "column": 1, "severity": "warning", "code": "W_MIXED_DIMENSIONS",
                      "message": f"dimension {n} on line {ln} and symbolic dimension {s} on line {ls}: results for "
                                 "one do not hold for the other"})
    diags.sort(key=lambda d: (d.get("line", 0), d.get("code", "")))
    errors = [d for d in diags if d.get("severity") == "error"]
    return {"ok": not errors, "diagnostics": diags, "errors": len(errors), "warnings": len(diags) - len(errors)}


def _one_edit(a: str, b: str) -> bool:
    if a == b or abs(len(a) - len(b)) > 1:
        return False
    if len(a) == len(b):
        diff = [i for i in range(len(a)) if a[i] != b[i]]
        if len(diff) == 1:
            return True
        return len(diff) == 2 and diff[1] == diff[0] + 1 and a[diff[0]] == b[diff[1]] and a[diff[1]] == b[diff[0]]
    s, t = (a, b) if len(a) < len(b) else (b, a)
    return any(t[:i] + t[i + 1:] == s for i in range(len(t)))


# ---------------------------------------------------------------- handoff

def handoff(job: str, format: str = "json"):
    """The state of a job for a new agent context or a person (format "json": a dict), or the job replayed as a
    script ("ws": each statement with its result, trust and handle as comments) or a Markdown report ("md")."""
    from . import jobs
    st = jobs.status(job)
    res = jobs.result(job)
    spec = jobs._read_json(jobs.os.path.join(jobs._job_path(job), "spec.json"), {}) or {}
    values = res.get("values") or []
    named = {}
    for v in values:
        if v.get("name") and v.get("ok"):
            named[v["name"]] = {"handle": v.get("handle"), "terms": v.get("terms"), "line": v["line"],
                                "preview": (v.get("output") or "")[:120]}
    failures = [{"line": v["line"], "statement": v["statement"][:120], "code": (v.get("error") or {}).get("code"),
                 "message": ((v.get("error") or {}).get("message") or "")[:200]} for v in values if not v.get("ok")]
    questions = []
    for d in lint(spec.get("script", "")).get("diagnostics", []):
        if d["code"] in ("W_CONVENTION_UNSET", "W_MIXED_DIMENSIONS"):
            questions.append(f"line {d['line']}: {d['message']}")
    if st.get("state") == "paused" and st.get("reason") == "budget":
        questions.append(f"the {st.get('resource', 'time')} budget ran out at statement {st.get('done')}: extend it "
                         "and resume, or stop here")
    if st.get("resumable"):
        questions.append(f"the job stopped ({st.get('reason')}); resume({st['job']!r}) continues from its checkpoint")
    for f in failures:
        questions.append(f"line {f['line']} failed with {f['code']}: {f['message']}")
    summary = {"job": st["job"], "state": st.get("state"), "reason": st.get("reason"), "engine": spec.get("engine"),
               "done": st.get("done"), "total": st.get("total"), "budget": spec.get("budget"),
               "used_seconds": st.get("used_seconds"), "named": named, "failures": failures,
               "open_questions": questions,
               "next": ("result(job)" if st.get("state") == "succeeded" else
                        "resume(job)" if st.get("resumable") or st.get("state") == "paused" else "status(job)")}
    if format == "json":
        return summary
    from .script import _statements
    by_line = {v["line"]: v for v in values}
    if format == "ws":
        lines = [f"# handoff of {st['job']} ({st.get('state')}), engine {spec.get('engine')}",
                 "# replay: wolfsymb run this-file.ws; each result is recorded below its statement"]
        for line, stmt in _statements(spec.get("script", "")):
            lines.append(stmt)
            v = by_line.get(line)
            if v is None:
                lines.append("# (not run yet)")
            elif v.get("ok"):
                tail = f"  [{v['handle'][:19]}]" if v.get("handle") else ""
                lines.append(f"# = {(v.get('output') or '')[:200]}{tail}  (exact)")
            else:
                lines.append(f"# ! {(v.get('error') or {}).get('code')}: {((v.get('error') or {}).get('message') or '')[:200]}")
        for q in questions:
            lines.append(f"# open: {q}")
        return "\n".join(lines) + "\n"
    if format == "md":
        rows = ["| Line | Statement | Result | Handle |", "|---:|---|---|---|"]
        for v in values:
            res_text = (v.get("output") or "")[:80] if v.get("ok") else f"**{(v.get('error') or {}).get('code')}**"
            rows.append(f"| {v['line']} | `{v['statement'][:60]}` | {res_text.replace('|', '/')} | "
                        f"{(v.get('handle') or '')[:15]} |")
        md = [f"# {st['job']}: {st.get('state')}", "",
              f"{st.get('done')} of {st.get('total')} statements, {st.get('used_seconds')} s used, engine "
              f"{spec.get('engine')}.", "", *rows]
        if questions:
            md += ["", "## Open questions", "", *[f"- {q}" for q in questions]]
        return "\n".join(md) + "\n"
    from .errors import UsageError
    raise UsageError("format is json, ws or md")


def _script_check_steps(steps, *opts):
    r = check_steps(list(steps) if isinstance(steps, (list, tuple)) else [steps])
    return r["ok"]


SCRIPT_FUNCTIONS = {"checkSteps": _script_check_steps}
