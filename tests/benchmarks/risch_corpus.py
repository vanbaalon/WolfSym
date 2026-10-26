"""Integration plan P7: a corpus of elementary integrands made by differentiating random elementary
expressions (exp/log/trig towers of depth <= 2, deterministic seeds), plus known non-elementary integrands.

    .venv/bin/python tests/benchmarks/risch_corpus.py [--n 220] [--seed 20261025] [--out risch_corpus.json]
    .venv/bin/python tests/benchmarks/risch_corpus.py --soundness 300     # the Risch core on 3 x 300 derivatives

For each generated F the integrand f = F' is integrated by ``integrate`` (all rules, then wolfsymb.risch)
and by ``wolfsymb.risch.decide`` alone. A result counts as solved when it is returned (integrate checks it
by differentiation) and R - F is numerically constant (two sample points). Reported: solved share, time,
leaf count of the result against F. The non-elementary list is run with special=False (an elementary answer
would be a bug; "decided" means NonElementaryError with a proof) and with special=True (special answers).
"""

from __future__ import annotations

import argparse
import json
import random
import statistics
import sys
import time

import wolfsymb as w
from wolfsymb import risch
from wolfsymb.errors import NonElementaryError, WolfSymbError

x = w.symbol("x")

NON_ELEMENTARY = [
    "exp(x^2)", "exp(-x^2)", "exp(x)/x", "exp(-x)/x", "1/log(x)", "sin(x)/x", "cos(x)/x", "sinh(x)/x",
    "cosh(x)/x", "sin(x^2)", "cos(x^2)", "exp(exp(x))", "x^x", "log(x)/(1-x)", "log(1+x)/x", "log(x)/(x+1)",
    "exp(x)*log(x)", "exp(x)/x^2", "exp(x^3)", "exp(1/x)", "log(log(x))", "1/log(x)^2", "x/log(x)",
    "log(x)/(x^2+1)", "atan(x)/x", "exp(x)*tan(x)", "exp(sin(x))", "sin(x)/x^2", "exp(x)/(x+1)",
    "x^2*exp(x^2)", "tan(x)/x", "log(sin(x))", "x*tan(x)", "1/(exp(x)+x)", "exp(x)/(x^2+1)", "x^2*exp(x^4)",
    "exp(-x)*log(x)", "log(x)^2/(1+x)", "exp(x)*log(x)^2", "log(x)*sin(x)", "exp(x^2+x)", "x^(x^2)",
]


def leaves(e) -> int:
    return w.leaf_count(e)


def random_expression(rng: random.Random, depth: int = 2):
    """A random elementary expression: sums of products of polynomials and functions nested <= depth."""
    polys = [x, x + 1, 2 * x, x ** 2, x ** 2 + 1, x - 1, 3 * x + 2, x ** 2 + x, x ** 3, 2 * x + 1]
    funcs = [w.exp, w.log, w.sin, w.cos, w.tan, w.atan]

    def atom(d):
        if d == 0 or rng.random() < 0.25:
            return rng.choice(polys)
        f = rng.choice(funcs)
        inner = atom(d - 1) if rng.random() < 0.4 else rng.choice(polys)
        if rng.random() < 0.3:
            inner = rng.choice([1, 2, -1, w.rational(1, 2)]) * inner
        return f(inner)

    def term(d):
        t = atom(d)
        r = rng.random()
        if r < 0.3:
            t = t * rng.choice(polys)
        elif r < 0.45:
            t = t * atom(d)
        elif r < 0.55:
            t = t / rng.choice(polys)
        elif r < 0.65:
            t = t ** 2
        return rng.choice([1, 2, -1, 3, w.rational(1, 2)]) * t

    F = term(depth)
    if rng.random() < 0.5:
        F = F + term(depth)
    return F


def numeric_constant_difference(R, F) -> bool:
    """R - F takes the same value at two points (complex values allowed)."""
    vals = []
    for pt in (w.rational(3, 10), w.rational(7, 10), w.rational(13, 10), w.rational(-2, 5)):
        try:
            v = complex(w.evaluate(w.substitute(R - F, {x: pt}), backend="arb", digits=20))
        except Exception:  # noqa: BLE001
            continue
        vals.append(v)
        if len(vals) == 2:
            break
    if len(vals) < 2:
        return False
    return abs(vals[0] - vals[1]) < 1e-9 * max(1.0, abs(vals[0]))


def generate(n: int, seed: int):
    rng = random.Random(seed)
    out, seen = [], set()
    while len(out) < n:
        F = random_expression(rng)
        if x not in w.free_symbols(F):
            continue
        f = w.diff(F, x)
        if f == 0 or leaves(f) > 90 or str(f) in seen:
            continue
        seen.add(str(f))
        out.append((F, f))
    return out


def run(n: int, seed: int, budget: float = 30.0):
    items = generate(n, seed)
    rows = []
    for i, (F, f) in enumerate(items):
        row = {"i": i, "F": str(F), "f": str(f), "leaves_F": leaves(F)}
        t0 = time.monotonic()
        try:
            with w.time_limit(budget):
                R = w.integrate(f, x)
            row["integrate"] = str(R)
            row["leaves_R"] = leaves(R)
            row["solved"] = numeric_constant_difference(R, F)
        except NonElementaryError as ex:
            row["solved"] = False
            row["error"] = "NOT ELEMENTARY (wrong): " + str(ex)[:200]
        except (WolfSymbError, Exception) as ex:  # noqa: BLE001
            row["solved"] = False
            row["error"] = f"{type(ex).__name__}: {str(ex)[:160]}"
        row["time"] = time.monotonic() - t0
        t0 = time.monotonic()
        try:
            risch._CACHE.clear()
            with w.time_limit(budget):
                Rr = risch.decide(f, x)
            row["risch_solved"] = Rr is not None and numeric_constant_difference(Rr, F)
            if Rr is not None:
                row["risch_leaves"] = leaves(Rr)
        except Exception as ex:  # noqa: BLE001
            row["risch_solved"] = False
            row["risch_error"] = f"{type(ex).__name__}: {str(ex)[:160]}"
        row["risch_time"] = time.monotonic() - t0
        rows.append(row)
        print(f"{i:4d} {'ok ' if row['solved'] else 'NO '} {'r' if row['risch_solved'] else '-'} "
              f"{row['time']:6.2f}s  {row['f'][:70]}", file=sys.stderr)
    nonel = []
    for s in NON_ELEMENTARY:
        f = w.parse(s)
        row = {"f": s}
        t0 = time.monotonic()
        try:
            with w.time_limit(budget):
                R = w.integrate(f, x, special=False)
            row["result"] = "ELEMENTARY ANSWER (bug?): " + str(R)
            row["status"] = "answer"
        except NonElementaryError as ex:
            row["status"] = "decided"
            row["proof"] = ex.data.get("proof", str(ex))
        except Exception as ex:  # noqa: BLE001
            row["status"] = "not solved"
            row["error"] = f"{type(ex).__name__}: {str(ex)[:160]}"
        row["time"] = time.monotonic() - t0
        try:
            with w.time_limit(budget):
                row["special"] = str(w.integrate(f, x))
        except Exception as ex:  # noqa: BLE001
            row["special"] = f"{type(ex).__name__}"
        nonel.append(row)
        print(f"  {row['status']:10s} {s:20s} {row.get('special', '')[:60]}", file=sys.stderr)
    solved = [r for r in rows if r["solved"]]
    rsolved = [r for r in rows if r["risch_solved"]]
    ratio = [r["leaves_R"] / r["leaves_F"] for r in solved]
    summary = {
        "n": len(rows), "solved": len(solved), "solved_share": len(solved) / len(rows),
        "risch_alone_solved": len(rsolved), "risch_alone_share": len(rsolved) / len(rows),
        "time_median": statistics.median(r["time"] for r in rows),
        "time_max": max(r["time"] for r in rows), "time_total": sum(r["time"] for r in rows),
        "risch_time_median": statistics.median(r["risch_time"] for r in rows),
        "leaf_ratio_median": statistics.median(ratio) if ratio else None,
        "leaf_ratio_mean": statistics.mean(ratio) if ratio else None,
        "leaf_ratio_max": max(ratio) if ratio else None,
        "wrong_nonelementary": sum(1 for r in rows if "wrong" in r.get("error", "")),
        "nonelementary_n": len(nonel),
        "nonelementary_decided": sum(1 for r in nonel if r["status"] == "decided"),
        "nonelementary_answered": sum(1 for r in nonel if r["status"] == "answer"),
        "nonelementary_special_answers": sum(1 for r in nonel if not r["special"].endswith("Error")),
    }
    return {"summary": summary, "rows": rows, "nonelementary": nonel}


def soundness(n: int, seeds=(1, 2, 3), budget: float = 20.0):
    """The Risch core alone (risch.risch_integrate) on n derivatives per seed: a "nonelementary" outcome is a
    wrong decision (every f is a derivative); reported with the undecided reasons."""
    from collections import Counter
    out = {"n": 0, "elementary": 0, "nonelementary_wrong": [], "undecided": 0, "reasons": Counter(), "time": 0.0}
    for seed in seeds:
        for F, f in generate(n, seed):
            t0 = time.monotonic()
            try:
                st, val = risch.risch_integrate(f, x, time.monotonic() + budget)
            except Exception as ex:  # noqa: BLE001
                st, val = "undecided", f"exception {type(ex).__name__}"
            out["time"] += time.monotonic() - t0
            out["n"] += 1
            if st == "elementary":
                out["elementary"] += 1
            elif st == "nonelementary":
                out["nonelementary_wrong"].append((str(f), val[:200]))
                print(f"WRONG: {f}: {val[:120]}", file=sys.stderr)
            else:
                out["undecided"] += 1
                reason = str(val).split(" (")[0].split(":")[0][:60]
                out["reasons"][reason] += 1
    out["reasons"] = dict(out["reasons"].most_common())
    out["wrong"] = len(out["nonelementary_wrong"])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=220)
    ap.add_argument("--seed", type=int, default=20261025)
    ap.add_argument("--out", default="tests/benchmarks/risch_corpus.json")
    ap.add_argument("--soundness", type=int, default=0, help="run the Risch core on N derivatives for seeds 1, 2, 3")
    a = ap.parse_args()
    if a.soundness:
        print(json.dumps(soundness(a.soundness), indent=1))
        return
    res = run(a.n, a.seed)
    with open(a.out, "w") as fh:
        json.dump(res, fh, indent=1)
    print(json.dumps(res["summary"], indent=1))


if __name__ == "__main__":
    main()
