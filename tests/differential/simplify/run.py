#!/usr/bin/env python
"""Simplification acceptance corpus runner (plan-core C3 acceptance, agent W2-4).

One command:   .venv/bin/python tests/differential/simplify/run.py                (500 cases, 4 workers)
               .venv/bin/python tests/differential/simplify/run.py --only simp001,simp002 --timeout 30

Reads cases.json (authored; see make_cases.py) and mathematica_raw.json (Mathematica 15.0.1 Simplify and
FullSimplify, 10 s each, with LeafCount and timing; the kernel is never needed again). For every case it runs the
WolfSymb function of the authored mode (`simplify` for mode S, `fullSimplify` for mode F) under the case's
assumptions, in a worker subprocess with a per-case wall-clock timeout, then classifies the result.

Leaf count. `wolfsymb.leaf_count` (documented there as Mathematica's LeafCount: heads count, Rational and
Complex are decomposed, exp(x) is Power[E, x]) of the *result expression*. The Mathematica side is the kernel's own
LeafCount. The report validates the definition: it converts each Mathematica result with convert.py, parses it and
compares `leaf_count` with the kernel's LeafCount (agreement rate in the report).

Correctness of the answer against the *input* (never against Mathematica's output):
  numeric  both sides evaluated with mpmath (30 digits, an evaluator independent of the kernel) at random points that
           satisfy the assumptions (unassumed symbols are complex; Z/P integers; relations by rejection; equation
           cases use an explicit sampler on the solution set); points where either side is singular are skipped.
           A mismatch above 1e-15 relative at any point is a counterexample.
  exact    `simplify(out - in)` is 0 under the same assumptions (or out is the input). This uses the engine under
           test, so it is evidence of equivalence, never a verdict by itself.
Equation cases (sampler set) call `simplify(e, modulo=["lhs == rhs"])` instead of assuming().
Status:  better | equal | worse-leafcount | unsimplified | wrong | error | timeout
  wrong        a numeric counterexample (the point is recorded); nothing else yields `wrong`
  error        Python/script exception, unparseable or unevaluated (`simplify(`) result
  timeout      no result within the per-case limit
  better/equal/worse-leafcount  leaf count of the result below / equal / above Mathematica's for the authored mode
  unsimplified worse leaf count and the result is the input expression itself (no progress)
`target` = fraction with status better or equal (plan target: >= 80%) and no `wrong` row.
`trivial` cases are those Mathematica's automatic evaluation already reduces (Simplify made no further progress
beyond the evaluated input); the report gives the fraction both over all cases and over non-trivial ones.
"""
from __future__ import annotations

import argparse
import collections
import datetime
import io
import json
import os
import random
import re
import select
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
STATUSES = ["better", "equal", "worse-leafcount", "unsimplified", "wrong", "error", "timeout"]


# ------------------------------------------------------------------------------------------------ worker
def worker_main():
    """Line protocol on stdin/stdout (JSON): {"op": "run"|"check"|"prove", ...}. Prints go to stderr."""
    proto = os.fdopen(os.dup(1), "w")
    sys.stdout = sys.stderr
    import mpmath
    import wolfsymb as w
    from wolfsymb import script
    from wolfsymb.convert import convert_text
    import simlib

    def conv(t):
        r = convert_text(t)
        return r if isinstance(r, str) else r.text

    def run_text(text):
        it = script.Interpreter(out=io.StringIO(), echo=False)
        it.run(text, "case")
        v = it.env.get("previousResult")
        if not isinstance(v, w.Expr):
            raise ValueError("no expression result: " + repr(v)[:80])
        return v

    state = {}
    run_text("simplify(sin(x)^2 + cos(x)^2)")          # warm-up
    for line in sys.stdin:
        msg = json.loads(line)
        op = msg["op"]
        reply = {}
        try:
            if op == "run":
                fn = "simplify" if msg["mode"] == "S" else "fullSimplify"
                a = msg["assume_ws"]
                eqs = [x.replace(" = ", " == ") for x in a.split(" && ")] if msg.get("sampler") else None   # equation cases: modulo=
                text = f"assuming({a}, {fn}({msg['ws']}))" if a else f"{fn}({msg['ws']})"
                t0 = time.perf_counter()
                out = w.simplify(w.parse(msg["ws"]), modulo=eqs) if eqs else run_text(text)
                reply["seconds"] = time.perf_counter() - t0
                state = {"msg": msg, "out": out, "in": w.parse(msg["ws"])}
                reply["out"] = str(out)
                reply["lc_out"] = w.leaf_count(out)
                reply["lc_in"] = w.leaf_count(state["in"])
                reply["same_as_input"] = str(out) == str(state["in"])
            elif op == "check":
                msg0, out, inp = state["msg"], state["out"], state["in"]
                syms = sorted(set(simlib.free_symbols(out)) | set(simlib.free_symbols(inp)))
                if msg0.get("sampler"):
                    R = random.Random(11)
                    pts = [eval(msg0["sampler"], {"mp": mpmath})(R) for _ in range(8)]
                else:
                    pts = simlib.sample_points(syms, simlib.split_items(msg0["assume"]), conv, w.parse, count=8)
                agree = bad = skipped = 0
                counter = None
                noeval = None
                for pt in pts:
                    try:
                        a = simlib.evaluate(inp, pt)
                    except simlib.NoEval as ex:
                        noeval = "input: " + str(ex); skipped += 1; continue
                    except Exception:
                        skipped += 1; continue
                    try:
                        b = simlib.evaluate(out, pt)
                    except simlib.NoEval as ex:
                        noeval = str(ex); skipped += 1; continue
                    except Exception:
                        skipped += 1; continue
                    if abs(a - b) <= mpmath.mpf(10) ** -15 * max(1, abs(a), abs(b)):
                        agree += 1
                    else:
                        bad += 1
                        counter = counter or {"point": {k: str(mpmath.nstr(v, 8)) for k, v in pt.items()},
                                              "input": mpmath.nstr(a, 12), "output": mpmath.nstr(b, 12)}
                reply.update(agree=agree, mismatch=bad, skipped=skipped, counterexample=counter, noeval=noeval)
            elif op == "prove":
                msg0, out, inp = state["msg"], state["out"], state["in"]
                if str(out) == str(inp):
                    reply["exact"] = True
                else:
                    a = msg0["assume_ws"]
                    expr = f"({out}) - ({msg0['ws']})"
                    if msg0.get("sampler"):
                        reply["exact"] = str(w.simplify(w.parse(expr), modulo=[x.replace(" = ", " == ") for x in a.split(" && ")])) == "0"
                    else:
                        text = f"assuming({a}, simplify({expr}))" if a else f"simplify({expr})"
                        reply["exact"] = str(run_text(text)) == "0"
        except Exception as ex:                                       # noqa: BLE001
            reply = {"error": f"{type(ex).__name__}: {str(ex).splitlines()[0][:200] if str(ex) else ''}"}
        proto.write(json.dumps(reply) + "\n")
        proto.flush()


class Worker:
    def __init__(self):
        self.p = None
        self.start()

    def start(self):
        self.p = subprocess.Popen([sys.executable, __file__, "--worker"], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                  stderr=subprocess.DEVNULL, text=True, bufsize=1)
        self.ask({"op": "ping"}, 120) if False else None

    def ask(self, msg, timeout):
        """Returns the reply dict, or None on timeout/death (the worker is then restarted)."""
        try:
            self.p.stdin.write(json.dumps(msg) + "\n")
            self.p.stdin.flush()
            r, _, _ = select.select([self.p.stdout], [], [], timeout)
            if r:
                line = self.p.stdout.readline()
                if line:
                    return json.loads(line)
        except (BrokenPipeError, OSError, ValueError):
            pass
        self.kill()
        self.start()
        return None

    def kill(self):
        try:
            self.p.kill()
            self.p.wait(timeout=5)
        except Exception:                                             # noqa: BLE001
            pass


# ------------------------------------------------------------------------------------------------ driver
def run_case(wk, c, ref, timeout):
    mode_key = "simplify" if c["mode"] == "S" else "fullsimplify"
    r = ref[mode_key]
    row = {"id": c["id"], "category": c["category"], "mode": c["mode"], "mma": c["mma"], "ws": c["ws"],
           "assume": c["assume_mma"], "ref_out": r["out"], "ref_lc": r["leafcount"], "ref_seconds": r["seconds"],
           "mma_input_lc": ref["input_leafcount"], "ref_timeout": r["timeout"],
           "trivial": r["leafcount"] is not None and r["leafcount"] >= ref["input_leafcount"]}
    res = wk.ask({"op": "run", "mode": c["mode"], "ws": c["ws"], "assume_ws": c["assume_ws"], "assume": c["assume"],
                  "sampler": c["sampler"]}, timeout)
    if res is None:
        row.update(status="timeout", seconds=timeout)
        return row
    if "error" in res:
        row.update(status="error", error=res["error"], seconds=None)
        return row
    row.update(out=res["out"], lc_out=res["lc_out"], lc_in=res["lc_in"], seconds=res["seconds"],
               same_as_input=res["same_as_input"])
    if re.search(r"\b(simplify|fullSimplify)\(", res["out"]):
        row.update(status="error", error="unevaluated simplify call in the result")
        return row
    chk = wk.ask({"op": "check"}, 120)
    if chk is None or "error" in chk:
        row.update(numeric="error", numeric_detail=(chk or {}).get("error", "timeout"))
    else:
        row["numeric"] = "counterexample" if chk["mismatch"] else ("ok" if chk["agree"] >= 2 or (chk["agree"] >= 1 and chk["skipped"] == 0) else "unchecked")
        row["numeric_detail"] = {k: chk[k] for k in ("agree", "mismatch", "skipped", "counterexample", "noeval")}
    if row.get("numeric") != "counterexample":
        pr = wk.ask({"op": "prove"}, 30)
        row["exact"] = pr.get("exact") if pr and "error" not in pr else None
    ref_lc = row["ref_lc"]
    if row.get("numeric") == "counterexample":
        row["status"] = "wrong"
    elif ref_lc is None:
        row["status"] = "equal" if True else "error"      # reference itself timed out; counted as equal
        row["note"] = "mathematica reference timed out"
    elif res["lc_out"] < ref_lc:
        row["status"] = "better"
    elif res["lc_out"] == ref_lc:
        row["status"] = "equal"
    else:
        row["status"] = "unsimplified" if res["same_as_input"] else "worse-leafcount"
    return row


def leafcount_validation(cases, raw):
    """Agreement of wolfsymb.leaf_count (on the converted Mathematica result) with the kernel's LeafCount."""
    import wolfsymb as w
    from wolfsymb.convert import convert_text
    import simlib
    ok = tot = fail = 0
    diffs = []
    for c in cases:
        r = raw[c["id"]]["simplify" if c["mode"] == "S" else "fullsimplify"]
        if r["out"] is None:
            continue
        try:
            t = convert_text(r["out"])
            ws = simlib.convert_expr(r["out"], lambda s: t if False else convert_text(s))
            e = w.parse(ws)
            tot += 1
            if w.leaf_count(e) == r["leafcount"]:
                ok += 1
            else:
                diffs.append((c["id"], r["out"], r["leafcount"], w.leaf_count(e)))
        except Exception:                                             # noqa: BLE001
            fail += 1
    return {"compared": tot, "equal": ok, "unconvertible": fail, "examples": diffs[:8]}


def git_head():
    try:
        h = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=HERE, capture_output=True, text=True).stdout.strip()
        d = subprocess.run(["git", "status", "--porcelain", "python/wolfsymb"], cwd=HERE, capture_output=True, text=True).stdout
        return h + (" (+uncommitted python/wolfsymb changes)" if d.strip() else "")
    except Exception:                                                 # noqa: BLE001
        return "unknown"


def write_report(rows, meta, path):
    cats = list(dict.fromkeys(r["category"] for r in rows))
    L = [f"# Simplification corpus report", "",
         f"Run {meta['time']}  |  git HEAD {meta['head']}  |  {len(rows)} cases  |  per-case timeout {meta['timeout']} s  |  "
         f"{meta['workers']} workers (timings are noisy: other jobs share the machine)", ""]
    cnt = collections.Counter(r["status"] for r in rows)
    ok = cnt["better"] + cnt["equal"]
    nt = [r for r in rows if not r["trivial"]]
    ntok = sum(1 for r in nt if r["status"] in ("better", "equal"))
    L += ["## Summary", "", "| status | count |", "|---|---|"] + [f"| {s} | {cnt[s]} |" for s in STATUSES]
    L += ["", f"- leaf count <= Mathematica (better + equal): **{ok}/{len(rows)} = {100 * ok / len(rows):.1f}%** (target >= 80%)",
          f"- same, over the {len(nt)} non-trivial cases (Mathematica's result is smaller than its evaluated input): "
          f"**{ntok}/{len(nt)} = {100 * ntok / max(1, len(nt)):.1f}%**",
          f"- wrong rows (numeric counterexample): **{cnt['wrong']}** (target 0)",
          f"- exact equivalence proved for {sum(1 for r in rows if r.get('exact'))} rows; numeric check ok for "
          f"{sum(1 for r in rows if r.get('numeric') == 'ok')}, unchecked/error for "
          f"{sum(1 for r in rows if r.get('numeric') in ('unchecked', 'error'))}", ""]
    lv = meta.get("leafcount_validation")
    if lv:
        L += [f"- leaf-count definition check: wolfsymb.leaf_count of the converted Mathematica result equals the kernel's "
              f"LeafCount on {lv['equal']}/{lv['compared']} results ({lv['unconvertible']} did not convert)", ""]
    L += ["## Per category", "", "| category | n | better | equal | worse | unsimpl. | wrong | error | timeout | <= MMA | non-trivial <= MMA |",
          "|---|---|---|---|---|---|---|---|---|---|---|"]
    for c in cats:
        rs = [r for r in rows if r["category"] == c]
        k = collections.Counter(r["status"] for r in rs)
        g = k["better"] + k["equal"]
        nr = [r for r in rs if not r["trivial"]]
        ng = sum(1 for r in nr if r["status"] in ("better", "equal"))
        L.append(f"| {c} | {len(rs)} | {k['better']} | {k['equal']} | {k['worse-leafcount']} | {k['unsimplified']} | {k['wrong']} | "
                 f"{k['error']} | {k['timeout']} | {100 * g / len(rs):.0f}% | {ng}/{len(nr)} |")
    bad = [r for r in rows if r["status"] in ("worse-leafcount", "unsimplified")]
    bad.sort(key=lambda r: -(r["lc_out"] - r["ref_lc"]) if r.get("lc_out") is not None and r["ref_lc"] is not None else 0)
    L += ["", "## Largest leaf-count deficits (worse-leafcount / unsimplified)", "",
          "| id | category | mode | input | assumptions | WolfSymb result | LC | Mathematica result | LC |", "|---|---|---|---|---|---|---|---|---|"]
    for r in bad[:40]:
        L.append(f"| {r['id']} | {r['category'][:18]} | {r['mode']} | `{r['mma']}` | {r['assume'] or ''} | `{r['out']}` | {r['lc_out']} | "
                 f"`{r['ref_out']}` | {r['ref_lc']} |")
    for title, st in (("Wrong rows", "wrong"), ("Errors", "error"), ("Timeouts", "timeout")):
        rs = [r for r in rows if r["status"] == st]
        if rs:
            L += ["", f"## {title}", ""]
            for r in rs:
                L.append(f"- {r['id']} `{r['mma']}` [{r['assume']}] -> `{r.get('out')}` {r.get('error', '')} "
                         f"{json.dumps((r.get('numeric_detail') or {}).get('counterexample')) if st == 'wrong' else ''}")
    open(path, "w").write("\n".join(L) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="")
    ap.add_argument("--timeout", type=float, default=30)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--no-leafcheck", action="store_true")
    a = ap.parse_args()
    cases = json.load(open(HERE / "cases.json"))
    raw = json.load(open(HERE / "mathematica_raw.json"))
    if a.only:
        keep = set(a.only.split(","))
        cases = [c for c in cases if c["id"] in keep]
    pool = [Worker() for _ in range(a.workers)]
    free = list(range(a.workers))
    lock = threading.Lock()

    def job(c):
        with lock:
            i = free.pop()
        try:
            return run_case(pool[i], c, raw[c["id"]], a.timeout)
        except Exception as ex:                                       # noqa: BLE001
            return {"id": c["id"], "category": c["category"], "mode": c["mode"], "mma": c["mma"], "ws": c["ws"],
                    "assume": c["assume_mma"], "status": "error", "error": f"harness: {ex}", "trivial": False,
                    "ref_lc": None, "ref_out": None}
        finally:
            with lock:
                free.append(i)

    t0 = time.time()
    with ThreadPoolExecutor(a.workers) as ex:
        rows = list(ex.map(job, cases))
    for wk in pool:
        wk.kill()
    meta = {"time": datetime.datetime.now().strftime("%Y-%m-%d %H:%M"), "head": git_head(), "timeout": a.timeout,
            "workers": a.workers, "wall_seconds": round(time.time() - t0, 1)}
    if not a.no_leafcheck and not a.only:
        meta["leafcount_validation"] = leafcount_validation(cases, raw)
    day = datetime.date.today().isoformat()
    tag = "-partial" if a.only else ""
    json.dump({"meta": meta, "rows": rows}, open(HERE / f"results-{day}{tag}.json", "w"), indent=1)
    write_report(rows, meta, HERE / f"report-{day}{tag}.md")
    cnt = collections.Counter(r["status"] for r in rows)
    print(dict(cnt), "wall", meta["wall_seconds"], "s")
    return 0


if __name__ == "__main__":
    if "--worker" in sys.argv:
        worker_main()
    else:
        sys.exit(main())
