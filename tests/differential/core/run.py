#!/usr/bin/env python
"""C0 core probe corpus runner.

One command:   .venv/bin/python tests/differential/core/run.py            (all rows, 4 workers)
               .venv/bin/python tests/differential/core/run.py --only core010,core024

Reads cases.json (Mathematica references frozen from kernel K7; the kernel is never needed again), runs
every probe through convert_text -> script.run_text (or the hand-written ws_native form when the converter
rejects the input), classifies the result, and writes results-<date>.json and report-<date>.md here.

Status per row:  equal | equivalent | worse form | unsupported | crash | wrong | unchecked
  equal        the canonical WolfSymb text of the answer is identical to the canonical text of the reference
  equivalent   same value, proved symbolically (difference simplifies to 0) or, labelled `numeric`, agreeing
               to 25 digits at 3 sample points (numeric evidence is never promoted to `equal`)
  worse form   equivalent but clearly larger than the reference
  unsupported  structured refusal, unknown function, unevaluated head, or no progress against a reference
               that did progress
  crash        Python-level exception (TypeError, ...), kernel timeout or process death
  wrong        numeric evidence that the answer differs from the reference at every sample point
  unchecked    the reference could not be compared automatically (see manual.json for judged rows)
The converter status is a separate column: `ok`, `unsupported via convert`, `unmapped head`.
"""
from __future__ import annotations

import argparse
import contextlib
import datetime
import io
import json
import os
import re
import signal
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).parent
STATUSES = ["equal", "equivalent", "worse form", "unsupported", "crash", "wrong", "unchecked"]
BUILTIN_ERR = re.compile(r"\b(TypeError|ValueError|AttributeError|KeyError|IndexError|RuntimeError|ZeroDivisionError|"
                         r"OverflowError|RecursionError|AssertionError|DivisionByZeroError|MemoryError)\b")


# ----------------------------------------------------------------------------------------------- helpers
def split_top(s: str, sep: str):
    """Splits s at top-level occurrences of sep (outside (), [], {} and strings)."""
    out, depth, cur, i, instr = [], 0, [], 0, False
    while i < len(s):
        ch = s[i]
        if instr:
            cur.append(ch)
            if ch == "\\" and i + 1 < len(s):
                cur.append(s[i + 1]); i += 1
            elif ch == '"':
                instr = False
        elif ch == '"':
            instr = True; cur.append(ch)
        elif ch in "([{":
            depth += 1; cur.append(ch)
        elif ch in ")]}":
            depth -= 1; cur.append(ch)
        elif depth == 0 and s.startswith(sep, i):
            out.append("".join(cur)); cur = []; i += len(sep); continue
        else:
            cur.append(ch)
        i += 1
    out.append("".join(cur))
    return out


def whole_wrapped(s: str, o: str, c: str) -> bool:
    if not (s.startswith(o) and s.endswith(c)):
        return False
    depth = 0
    for i, ch in enumerate(s):
        depth += ch == o
        depth -= ch == c
        if depth == 0 and i < len(s) - 1:
            return False
    return True


def parse_tree(s: str):
    s = s.strip()
    if whole_wrapped(s, "{", "}"):
        inner = s[1:-1].strip()
        return ("list", [parse_tree(p) for p in split_top(inner, ",")] if inner else [])
    parts = split_top(s, "->")
    if len(parts) == 2:
        return ("rule", parse_tree(parts[0]), parse_tree(parts[1]))
    m = re.match(r"^([A-Za-z]\w*\([^()=]*\))\s*=\s*(.*)$", s)        # ws `y(t) = rhs` ~ Mathematica `y[t] -> rhs`
    if m:
        return ("rule", ("leaf", m.group(1)), ("leaf", m.group(2)))
    return ("leaf", s)


def ev(text: str, timeout: int = 60) -> str:
    """Runs ws text in a fresh interpreter and returns the last printed line (raises on error)."""
    from wolfsymb import script
    buf = io.StringIO()
    it = script.Interpreter(out=buf, echo=True)
    it.run(text, "probe")
    lines = [ln for ln in buf.getvalue().splitlines() if ln.strip() and not ln.lstrip().startswith("»")]
    if not lines:
        raise ValueError("no output")
    return lines[-1].strip()


def conv(text: str) -> str:
    from wolfsymb.convert import convert_text
    ws = convert_text(text)
    ws = ws if isinstance(ws, str) else getattr(ws, "text", str(ws))
    return "\n".join(ln for ln in ws.splitlines() if not ln.startswith("#")).strip()


def tokens(s: str) -> int:
    return len(re.findall(r"[A-Za-z_]\w*|\d+(?:\.\d+)?", s))


def norm(s: str) -> str:
    return re.sub(r"\s+", "", s)


# ------------------------------------------------------------------------------------- numeric evidence
NUM = re.compile(r"([+-]?)\s*(\d+(?:\.\d*)?(?:e[+-]?\d+)?)\s*(\*?\s*I)?|([+-]?)\s*I\b")


def parse_number(s: str):
    import mpmath
    mpmath.mp.dps = 30
    s = s.strip().replace("0e-", "0e-")
    if s in ("Indeterminate", "oo", "-oo", "zoo") or re.search(r"[A-HJ-Za-hj-z]", s.replace("e-", "").replace("e+", "")):
        raise ValueError(s)
    total = mpmath.mpc(0)
    pos = 0
    for m in NUM.finditer(s):
        if m.group(2) is not None:
            v = mpmath.mpf(m.group(2))
            v = -v if m.group(1) == "-" else v
            total += v * (1j if m.group(3) else 1)
        else:
            total += -1j if m.group(4) == "-" else 1j
    return total


def free_symbols(*texts):
    names = set()
    for t in texts:
        t = re.sub(r"\[[^\]]*:[^\]]*\]", "", t)
        t = re.sub(r"\broot\(([^()]|\([^()]*\))*,\s*\d+\)", "0", t)       # the polynomial variable of root() is bound
        for m in re.finditer(r"(?<![\w.])([a-z])(?![\w(])", t):
            if m.group(1) not in "ei":
                names.add(m.group(1))
        for m in re.finditer(r"(?<![\w.])(C\d+)(?![\w(])", t):
            names.add(m.group(1))
    return sorted(names)


def sample_point(names, p, ints=()):
    out = {}
    for j, nm in enumerate(names):
        if nm in ints:                                  # generated integer constants (ConditionalExpression)
            out[nm] = str(-2 + 3 * p + j)
        elif nm in "nkm" and len(nm) == 1:
            out[nm] = str(3 + p + j % 2)
        else:
            out[nm] = str(Fraction(2 + (ord(nm[0]) * 7 + 5 * p + 3 * j) % 9, 5 + p))
    return out


def mp_eval(text: str, pt: dict):
    """Independent mpmath evaluation of an elementary ws expression (radicals, exp, log, trig): the fallback when
    the interpreter's own N refuses (it does for some nested radicals). None when the text is not elementary."""
    import mpmath
    mpmath.mp.dps = 40
    if re.search(r"\b(?!sqrt|log|exp|sin|cos|tan|pi|I\b)[A-Za-z_]\w*\(", text):
        return None
    t = text
    for k in sorted(pt, key=len, reverse=True):
        t = re.sub(rf"(?<![\w.]){k}(?![\w(])", f"({pt[k]})", t)
    if re.search(r"(?<![\w.])[A-HJ-Za-hj-z_]\w*(?![\w(])", re.sub(r"\b(sqrt|log|exp|sin|cos|tan|pi)\b", "", t)):
        return None
    t = re.sub(r"\b\d+\b", lambda m: f"mpf({m.group(0)})", t).replace("^", "**")
    t = re.sub(r"\bI\b", "mpc(0,1)", t)
    env = {k: getattr(mpmath, k) for k in ("sqrt", "log", "exp", "sin", "cos", "tan", "pi", "mpf", "mpc")}
    try:
        return mpmath.mpmathify(eval(t, {"__builtins__": {}}, env))
    except Exception:
        return None


def numeric_cmp(o: str, r: str, ints=(), cond=None, shift=None):
    """'numeric' when both agree at every finite sample point, 'differ' when they disagree at every finite
    point, None when it cannot be decided."""
    import mpmath
    names = free_symbols(o, r)
    agree = disagree = 0
    for p in range(3):
        pt = sample_point(names, p, ints)
        if shift and shift[0] in pt:                    # series: sample on the other side of the expansion point
            pt[shift[0]] = str(Fraction(shift[1]) + Fraction(1, p + 3))
        if cond is not None:                            # side condition of a ConditionalExpression
            try:
                cpre = "".join(f"{k} := {v}\n" for k, v in pt.items())
                if ev(cpre + cond).strip() != "true":
                    continue
            except Exception:
                pass
        pre = "".join(f"{k} := {v}\n" for k, v in pt.items())
        try:
            try:
                a = parse_number(ev(pre + f"N({o}, 30)"))
            except Exception:
                a = mp_eval(o, pt)
                if a is None:
                    raise
            try:
                b = parse_number(ev(pre + f"N({r}, 30)"))
            except Exception:
                b = mp_eval(r, pt)
                if b is None:
                    raise
        except Exception:
            continue
        if abs(a - b) <= mpmath.mpf(10) ** -25 * max(1, abs(a), abs(b)):
            agree += 1
        else:
            disagree += 1
    if agree >= 2 and disagree == 0:
        return "numeric"
    if disagree >= 2 and agree == 0:
        return "differ"
    return None


# ------------------------------------------------------------------------------------------ comparison
def series_ws(ref: str):
    """SeriesData[x, x0, {c...}, nmin, nmax, den] -> ws polynomial (without the O term)."""
    args = split_top(ref.strip()[len("SeriesData["):-1], ",")
    var, x0, coeffs, nmin, nmax, den = [a.strip() for a in args]
    cs = [c.strip() for c in split_top(coeffs.strip()[1:-1], ",")]
    base = "(1/x)" if x0 == "Infinity" else (f"({var} - ({conv(x0)}))" if x0 != "0" else var)
    if x0 == "Infinity":
        base = f"(1/{var})"
    terms = []
    for k, c in enumerate(cs):
        e = Fraction(int(nmin) + k, int(den))
        if c == "0":
            continue
        terms.append(f"({conv(c)}) * {base}^({e})")
    return " + ".join(terms) if terms else "0"


ROOT_RE = re.compile(r"Root\[(.*?)\s*&\s*,\s*(\d+)\s*(?:,\s*0\s*)?\]")


def sub_roots(ref: str):
    """Mathematica Root[poly & , k, 0] -> placeholder symbols (the converter has no Root), and the ws text
    `root(poly in x, k)` each placeholder stands for (the root object of core plan C1a)."""
    mapping = {}

    def one(m):
        ph = f"RootPh{len(mapping)}"
        poly = conv(re.sub(r'#1?', 'x', m.group(1)))
        mapping[ph] = ev(f"root({poly}, {m.group(2)})")   # the canonical flat form: no free symbol x
        return ph

    return ROOT_RE.sub(one, ref), mapping



def strip_conditional(ref: str):
    """ConditionalExpression[v, cond] -> (v, [cond...]). The condition is a side condition: values are
    compared on the region it describes (generated integer constants are sampled at integers)."""
    conds = []
    key = "ConditionalExpression["
    while key in ref:
        i = ref.index(key)
        j, depth = i + len(key), 1
        while depth:
            depth += {"[": 1, "]": -1}.get(ref[j], 0)
            j += 1
        args = split_top(ref[i + len(key):j - 1], ",")
        conds += [a.strip() for a in args[1:]]
        ref = ref[:i] + "(" + args[0].strip() + ")" + ref[j:]
    return ref, conds


def rename_constants(ref: str):
    """Mathematica generated constants C[k] -> WolfSymb's Ck."""
    return re.sub(r"\bC\[(\d+)\]", r"C\1", ref)


def machine_numbers_cmp(o: str, r: str):
    """Two inexact numeric answers (the interpreter refuses decimal literals): agree to 12 digits."""
    import mpmath
    if not (re.search(r"\d\.\d", o) and re.search(r"\d\.\d", r)):
        return None
    try:
        a, b = parse_number(o), parse_number(r)
    except Exception:
        return None
    return "numeric" if abs(a - b) <= mpmath.mpf(10) ** -12 * max(1, abs(a), abs(b)) else "differ"

def leaf_cmp(o: str, r_ref: str):
    """Compares a WolfSymb leaf text with a Mathematica InputForm leaf. Returns (level, detail)."""
    r_ref = rename_constants(r_ref)
    r_ref, conds = strip_conditional(r_ref)
    ints = set()
    cws = None
    for c in conds:                                     # Element[C1, Integers] and conjunctions of them
        for m in re.finditer(r"Element\[(C\d+), Integers\]", c):
            ints.add(m.group(1))
    if conds and not all(re.fullmatch(r"(Element\[C\d+, Integers\]|&&|\s|\(|\))+", c) for c in conds):
        try:
            cws = " and ".join(f"({conv(c)})" for c in conds)
        except Exception:
            cws = None
    series_pt = None
    sm = re.match(r"SeriesData\[(\w+), (-?\d+(?:/\d+)?),", r_ref)
    if sm:
        series_pt = (sm.group(1), sm.group(2))
    mn = machine_numbers_cmp(o, r_ref)
    if mn:
        return mn, ""
    try:
        if r_ref.startswith("SeriesData["):
            r_ws = series_ws(r_ref)
            o = re.sub(r"\s*\+\s*O\(.*\)\s*$", "", o)
        else:
            r_ref, rmap = sub_roots(r_ref)
            r_ref = re.sub(r"Inequality\[(.*?), Less, (.*?), Less, (.*?)\]", r"(\1 < \2 && \2 < \3)", r_ref)
            r_ws = conv(r_ref).replace("ProductLog(", "productLog(")
            for ph, w in rmap.items():
                r_ws = re.sub(ph + r"(?!\d)", lambda _m, w=w: w, r_ws)
            if "mmaUnsupported" in r_ws or "mmaRule" in r_ws:
                return "unknown", "reference does not convert"
        rc = ev(r_ws)
        oc = ev(o)
    except Exception as ex:
        return "unknown", "compare error: " + str(ex).splitlines()[0][:80]
    if norm(oc) == norm(rc):
        return "equal", ""
    if re.search(r"<|>", rc) and re.search(r"<|>", oc):
        rel = relation_cmp(oc, rc)
        if rel:
            return rel, ""
    if re.search(r"(?<![<>=!])=(?!=)|<|>|\band\b|\bor\b", rc) or re.search(r"(?<![<>=!])=(?!=)|<|>", oc):
        return "unknown", "relation"
    try:
        d = ev(f"simplify(({o}) - ({r_ws}))")
        if d.strip() == "0":
            return "symbolic", ""
    except Exception:
        pass
    n = numeric_cmp(o, r_ws, ints, cws)
    if n is None and series_pt is not None:      # branch of log(x - x0) differs between sides: also try x > x0
        n = numeric_cmp(o, r_ws, ints, cws, series_pt)
    if n != "numeric" and re.search(r"\bC\d+\b", o + r_ws):     # generated constants: try renamed families
        n = constants_permuted(o, r_ws, ints, cws) or (None if n == "differ" else n)   # a reparametrisation is not "wrong"
    if n == "numeric":
        return "numeric", ""
    if n == "differ":
        return "differ", ""
    return "unknown", "undecided"


def constants_permuted(o, r_ws, ints, cws):
    """The numbering of generated constants is arbitrary: compare under every renaming of C1..Cn."""
    import itertools
    names = sorted(set(re.findall(r"\bC\d+\b", o + r_ws)))
    if len(names) > 4:
        return None
    for perm in itertools.permutations(names):
        mp = dict(zip(names, perm))
        if all(k == v for k, v in mp.items()):
            continue
        r2 = re.sub(r"\bC\d+\b", lambda m: mp[m.group(0)], r_ws)
        if numeric_cmp(o, r2, ints, cws) == "numeric":
            return "numeric"
    return None


def relation_cmp(o: str, r: str):
    """Two univariate conditions agree in truth value at 41 rational sample points (numeric evidence only)."""
    names = set(free_symbols(o, r))
    if len(names) != 1:
        return None
    v = names.pop()
    pts = [str(Fraction(k, 4)) for k in range(-20, 21)]
    try:
        lines = "".join(f"{v} := {p}\n{o}\n{r}\n" for p in pts)
        from wolfsymb import script
        buf = io.StringIO()
        script.Interpreter(out=buf, echo=True).run(lines, "probe")
        vals = [ln.strip() for ln in buf.getvalue().splitlines() if ln.strip() in ("true", "false")]
    except Exception:
        return None
    if len(vals) != 2 * len(pts):
        return None
    return "numeric" if all(vals[2 * i] == vals[2 * i + 1] for i in range(len(pts))) else "differ"


RANK = {"equal": 0, "symbolic": 1, "numeric": 2, "unknown": 3, "differ": 4}


def tree_cmp(to, tr_text_tree):
    """Recursively compares a ws output tree with a reference tree; unordered for lists."""
    ko, kr = to[0], tr_text_tree[0]
    if kr == "list" and len(tr_text_tree[1]) == 1 and ko != "list":          # {{y -> expr}} vs bare expr
        return tree_cmp(to, tr_text_tree[1][0])
    if (kr == "list" and len(tr_text_tree[1]) == 1 and ko == "list" and tr_text_tree[1][0][0] == "list"
            and all(i[0] != "list" for i in to[1])):                                 # {{a -> .., b -> ..}} vs {a = .., b = ..}
        return tree_cmp(to, tr_text_tree[1][0])
    if kr == "rule" and ko == "leaf":
        return tree_cmp(to, tr_text_tree[2])
    if ko != kr:
        return "unknown", "shape differs"
    if ko == "leaf":
        return leaf_cmp(to[1], tr_text_tree[1])
    if ko == "rule":
        a = leaf_cmp(to[1][1] if to[1][0] == "leaf" else "", tr_text_tree[1][1] if tr_text_tree[1][0] == "leaf" else "")
        b = tree_cmp(to[2], tr_text_tree[2])
        worst = max((a[0], b[0]), key=RANK.get)
        return worst, a[1] or b[1]
    lo, lr = to[1], tr_text_tree[1]
    if len(lo) != len(lr):
        return "unknown", "list lengths differ"
    used, worst, det = set(), "equal", ""
    for item in lo:
        best = None
        for j, ritem in enumerate(lr):
            if j in used:
                continue
            res = tree_cmp(item, ritem)
            if best is None or RANK[res[0]] < RANK[best[1][0]]:
                best = (j, res)
            if res[0] == "equal":
                break
        if best is None:
            return "unknown", "unmatched"
        used.add(best[0])
        if RANK[best[1][0]] > RANK[worst]:
            worst, det = best[1]
    return worst, det


def peel(stmt: str) -> str:
    """Removes assuming(cond, X) and withDomain(list, X) wrappers."""
    while True:
        m = re.match(r"^(assuming|withDomain)\((.*)\)$", stmt)
        if not m:
            return stmt
        parts = split_top(m.group(2), ",")
        stmt = ",".join(parts[1:]).strip() if len(parts) > 1 else stmt
        if len(parts) <= 1:
            return stmt


def has_assumption(ws: str) -> bool:
    return bool(re.search(r"\bassuming\(", ws)) or "assumptions" in ws


def no_progress(ws: str, out: str) -> bool:
    """True when the answer is the input head again, or the input with its outer call removed."""
    stmt = peel(ws.strip().splitlines()[-1].strip())
    m = re.match(r"^([A-Za-z_]\w*)\((.*)\)$", stmt)
    if not m:
        return False
    om = re.match(r"^([A-Za-z_]\w*)\((.*)\)$", out.strip())
    if om and om.group(1).lower() == m.group(1).lower() and whole_wrapped(out.strip()[len(om.group(1)):], "(", ")"):
        return True
    wrappers = {"simplify", "fullsimplify", "refine", "together", "normal", "complexexpand", "powerexpand",
                "trigexpand", "functionexpand"}
    if m.group(1).lower() in wrappers:
        first = split_top(m.group(2), ",")[0]
        try:
            return norm(ev(first)) == norm(out)
        except Exception:
            return False
    return False


# ------------------------------------------------------------------------------------------- one probe
def run_one(case: dict) -> dict:
    row = {"id": case["id"], "input": case["input"], "group": case["group"], "convert": "ok"}
    ref = case["mathematica"]["inputform"]
    t0 = time.time()

    class Timeout(Exception):
        pass

    def on_alarm(*_):
        raise Timeout()

    signal.signal(signal.SIGALRM, on_alarm)
    ws = None
    try:
        ws = conv(case["input"])
        if "mmaUnsupported" in ws:
            row["convert"] = "unsupported via convert"
            ws = case.get("ws_native")
        elif "* Element *" in ws:                  # \[Element] is not parsed: silently wrong conversion
            row["convert"] = "wrong conversion"
            row["convert_error"] = "\\[Element] converted to the product x * Element * Reals"
            ws = case.get("ws_native")
        elif "mmaRule(" in ws:
            row["convert"] = "unmapped head"
    except Exception as ex:                                   # converter crash
        row["convert"] = "unsupported via convert"
        row["convert_error"] = str(ex).splitlines()[0][:120]
        ws = case.get("ws_native")
    row["ws"] = ws
    if not ws:
        row.update(status="unsupported", evidence="no .ws form", out=None, seconds=0.0,
                   note="no working .ws form exists; converter rejects the input")
        return row
    signal.alarm(90)
    out, err = None, None
    try:
        out = ev(ws)
    except Timeout:
        err = "Timeout: > 90 s"
    except BaseException as ex:                                # noqa: BLE001
        err = f"{type(ex).__name__}: {str(ex).splitlines()[0][:200]}" if str(ex) else type(ex).__name__
    finally:
        signal.alarm(0)
    row["seconds"] = round(time.time() - t0, 3)
    row["out"] = out
    if err is not None:
        row["error"] = err
        if "CompatibilityError" in err and row["convert"] == "ok":
            row["convert"] = "unsupported via convert"
        if "UnknownFunctionError" in err and row["convert"] == "ok":
            row["convert"] = "unmapped head"
        if BUILTIN_ERR.search(err) or err.startswith("Timeout"):
            row.update(status="crash", evidence="exception")
        else:
            row.update(status="unsupported", evidence="structured error")
        return row
    try:
        level, detail = tree_cmp(parse_tree(out), parse_tree(ref))
    except Exception as ex:                                    # comparator failure is not a kernel verdict
        level, detail = "unknown", "comparator: " + str(ex)[:80]
    lc = case["mathematica"]["leafcount"]
    row["size_ratio"] = round(tokens(out) / max(1, lc), 2)
    if level == "equal":
        row.update(status="equal", evidence="canonical text")
    elif no_progress(ws, out):
        row.update(status="unsupported", evidence="no progress")
    elif level in ("symbolic", "numeric"):
        worse = tokens(out) > 1.5 * lc + 3
        row.update(status="worse form" if worse else "equivalent",
                   evidence="symbolic" if level == "symbolic" else "numeric (not proved)")
    elif level == "differ" and has_assumption(ws):
        row.update(status="unchecked", evidence="numeric disagreement under an assumption that sampling cannot enforce")
    elif level == "differ":
        row.update(status="wrong", evidence="numeric disagreement")
    else:
        am = re.match(r"^Integrate\[(.*), ([a-z])\]$", case["input"])        # indefinite integral: check d/dx
        if am and level == "unknown":
            try:
                f_ws = conv(am.group(1))
                if numeric_cmp(ev(f"diff[{am.group(2)}]({out})"), f_ws) == "numeric":
                    row.update(status="equivalent", evidence="numeric (derivative of the antiderivative)")
                    return row
            except Exception:
                pass
        row.update(status="unchecked", evidence=detail or "undecided")
    return row


# --------------------------------------------------------------------------------------------- driver
def apply_manual(rows):
    path = HERE / "manual.json"
    manual = json.load(open(path)) if path.exists() else {}
    for r in rows:
        m = manual.get(r["id"])
        if m and r["status"] == "unchecked" and (m.get("out") is None or norm(m["out"]) == norm(r.get("out") or "")):
            r.update(status=m["status"], evidence="manual: " + m.get("evidence", "judged"), note=m.get("note", ""))
        elif m and r["status"] == "unchecked":
            r["note"] = "manual verdict stale (output changed)"


def worker(case_id: str):
    cases = {c["id"]: c for c in json.load(open(HERE / "cases.json"))}
    print(json.dumps(run_one(cases[case_id])))


def spawn(case_id: str) -> dict:
    try:
        p = subprocess.run([sys.executable, str(Path(__file__)), "--one", case_id], capture_output=True, text=True,
                           timeout=150)
        for ln in reversed(p.stdout.splitlines()):
            if ln.startswith("{"):
                return json.loads(ln)
        tail = (p.stderr.strip().splitlines() or ["no output"])[-1][:160]
        return {"id": case_id, "status": "crash", "evidence": f"process died (rc={p.returncode}): {tail}"}
    except subprocess.TimeoutExpired:
        return {"id": case_id, "status": "crash", "evidence": "process timeout"}


def report(rows, cases, date):
    groups = []
    for c in cases:
        if c["group"] not in groups:
            groups.append(c["group"])
    conv_counts = {}
    for r in rows:
        conv_counts[r.get("convert", "?")] = conv_counts.get(r.get("convert", "?"), 0) + 1
    L = [f"# Core probe corpus report {date}", "",
         f"{len(rows)} probes; Mathematica references frozen from K7 (`mathematica_raw.json`). "
         "WolfSymb status per row; `numeric` evidence is labelled and never counted as `equal`.", "",
         "| Group | " + " | ".join(STATUSES) + " | total |", "|---|" + "---|" * (len(STATUSES) + 1)]
    tot = {s: 0 for s in STATUSES}
    for g in groups:
        rs = [r for r in rows if r["group"] == g]
        cnt = {s: sum(r["status"] == s for r in rs) for s in STATUSES}
        for s in STATUSES:
            tot[s] += cnt[s]
        L.append(f"| {g} | " + " | ".join(str(cnt[s]) for s in STATUSES) + f" | {len(rs)} |")
    L.append("| **All** | " + " | ".join(str(tot[s]) for s in STATUSES) + f" | {len(rows)} |")
    L += ["", "Converter status (separate column): " + ", ".join(f"{k}: {v}" for k, v in sorted(conv_counts.items())), ""]
    wrong = [r for r in rows if r["status"] == "wrong"]
    L += ["## Wrong rows", ""] + ([f"- `{r['input']}`: WolfSymb `{r['out']}`; Mathematica `{r['reference']}`" for r in wrong]
                                  or ["none"]) + [""]
    L += ["## All rows", "", "| id | group | input | convert | status | evidence | WolfSymb | Mathematica | s |", "|---|---|---|---|---|---|---|---|---|"]
    esc = lambda s: str(s if s is not None else "").replace("|", "\\|").replace("\n", " ")[:90]
    for r in rows:
        L.append(f"| {r['id']} | {r['group']} | `{esc(r['input'])}` | {r.get('convert','')} | {r['status']} | "
                 f"{esc(r.get('evidence'))} | `{esc(r.get('out') or r.get('error'))}` | `{esc(r.get('reference'))}` | "
                 f"{r.get('seconds','')} |")
    return "\n".join(L) + "\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--one")
    ap.add_argument("--only")
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    if a.one:
        return worker(a.one)
    cases = json.load(open(HERE / "cases.json"))
    sel = [c for c in cases if not a.only or c["id"] in a.only.split(",")]
    with ThreadPoolExecutor(a.jobs) as ex:
        rows = list(ex.map(lambda c: spawn(c["id"]), sel))
    byid = {c["id"]: c for c in cases}
    for r in rows:
        r.setdefault("input", byid[r["id"]]["input"])
        r.setdefault("group", byid[r["id"]]["group"])
        r.setdefault("convert", "?")
        r["reference"] = byid[r["id"]]["mathematica"]["inputform"]
    apply_manual(rows)
    date = datetime.date.today().isoformat()
    tag = "-partial" if a.only else ""
    json.dump(rows, open(HERE / f"results-{date}{tag}.json", "w"), indent=1)
    (HERE / f"report-{date}{tag}.md").write_text(report(rows, sel, date))
    cnt = {s: sum(r["status"] == s for r in rows) for s in STATUSES}
    print(json.dumps(cnt))
    print("wrong:", [r["id"] for r in rows if r["status"] == "wrong"])


if __name__ == "__main__":
    main()
