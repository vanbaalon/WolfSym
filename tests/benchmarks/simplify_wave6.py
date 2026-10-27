"""Everyday Simplify/FullSimplify against Mathematica 15 on fresh inputs (core plan wave 6, W6-10).

    .venv/bin/python tests/benchmarks/simplify_wave6.py generate   # writes simplify_wave6_inputs.json
    .venv/bin/python tests/benchmarks/simplify_wave6.py run        # WolfSymb side -> simplify_wave6_wolfsymb.json
    (Mathematica side: simplify_wave6.wl through Wolfbook on the existing kernel -> simplify_wave6_mathematica.json)
    .venv/bin/python tests/benchmarks/simplify_wave6.py compare    # -> simplify_wave6_comparison.json and a table

Both systems cache Simplify results, so a repeated call times a table lookup. Every case is therefore a template with
an integer parameter k, and a timing is the mean first-call time over VARIANTS distinct values of k (each expression
is new to the system when it is simplified). WolfSymb: median of 3 runs over the same variants, with the simplify
result memo cleared before each run (wolfsymb.simplifyext.memo_clear); the process is warmed by a few unrelated
simplifications first, as the Mathematica kernel is warm. Mathematica: one run over the variants (a second run would
hit its cache), AbsoluteTiming per call (the system cache is not cleared: every variant is a new expression).

Signature (must agree between the systems): round(10^10 * value of the result for the first variant at a point that
satisfies the assumptions), so a fast wrong answer cannot count as a win. Leaf counts of both results (first variant)
are reported next to the timings.
"""
from __future__ import annotations

import json
import os
import platform
import statistics
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
INPUT = HERE / "simplify_wave6_inputs.json"
VARIANTS = 20
K0 = 2  # variant j uses k = K0 + j

# (id, mode S|F, template with {k}, assumptions (WolfSymb text or ""), evaluation point)
P = {"x": "7/5", "y": "2/3", "z": "5/7", "a": "9/4", "b": "3/4", "t": "3/7", "w": "5/3", "m": "4/3", "c": "11/3",
     "v": "1/3", "M": "5/2", "s": "13/2", "p": "6/5"}
CASES = [
    # rational parts next to transcendental atoms
    ("rat-plus-symbol", "S", "(x^2 - {k}^2)/(x + {k}) + y", ""),
    ("rat-plus-sin", "S", "(x^2 - {k}^2)/(x + {k}) + sin(y)", ""),
    ("rat-plus-log-exp", "S", "(x^2 - {k}^2)/(x + {k}) + log(exp(y))", ""),
    ("cubic-over-linear", "S", "(x^3 - {k}^3)/(x - {k})", ""),
    ("difference-of-fractions", "S", "1/(x - {k}) - 1/(x + {k})", ""),
    ("quadratic-over-linear", "S", "(x^2 + ({k} + 1)*x + {k})/(x + 1)", ""),
    ("square-difference", "S", "(x + {k})^2 - (x - {k})^2", ""),
    ("fractions-plus-cos", "S", "x/(x + {k}) + {k}/(x + {k}) + cos(y)", ""),
    ("two-variable-quotient", "S", "(a^2 - {k}^2*b^2)/(a - {k}*b)", ""),
    ("nested-fraction", "S", "(1/x + 1/{k})/(1/x - 1/{k})", ""),
    ("partial-fraction-sum", "S", "1/(x*(x + {k})) + 1/({k}*(x + {k}))", ""),
    ("rat-times-exp", "S", "(x^2 - {k}^2)/(x - {k})*exp(y)", ""),
    # trigonometric and hyperbolic identities
    ("pythagoras-plus-k", "S", "sin(x)^2 + cos(x)^2 + {k}", ""),
    ("pythagoras-scaled", "S", "{k}*sin(x)^2 + {k}*cos(x)^2", ""),
    ("double-angle-quotient", "S", "sin(2*x)/({k}*sin(x))", ""),
    ("cos4-minus-sin4", "S", "{k}*(cos(x)^4 - sin(x)^4)", ""),
    ("tan-times-cos", "S", "tan(x)*cos(x) + {k}", ""),
    ("one-minus-cos2", "S", "1 - cos(x)^2 + {k}*sin(x)^2", ""),
    ("cosh2-minus-sinh2", "S", "cosh(x)^2 - sinh(x)^2 + {k}", ""),
    ("sin-addition", "S", "{k}*(sin(x)*cos(y) + cos(x)*sin(y))", ""),
    ("half-angle", "S", "(1 - cos(2*x))/({k}*sin(x)^2)", ""),
    ("sec-tan", "F", "sec(x)^2 - tan(x)^2 + {k}", ""),
    # logarithms, exponentials and powers under assumptions
    ("log-power", "S", "log(x^{k})", "x > 0"),
    ("exp-log-sum", "S", "exp(log(x) + {k})", ""),
    ("log-quotient", "S", "log({k}*x) - log(x)", "x > 0"),
    ("sqrt-square", "S", "sqrt(x^2) + {k}", "x > 0"),
    ("exp-k-log", "S", "exp({k}*log(x))", ""),
    ("log-exp-real", "S", "log(exp({k}*y))", "element(y, reals)"),
    ("sqrt-k2-x2", "S", "sqrt({k}^2*x^2)", "x > 0"),
    ("abs-positive", "S", "abs(x) + {k}*x", "x > 0"),
    ("power-of-power", "S", "(x^{k})^(1/{k})", "x > 0"),
    # radicals
    ("conjugate-product", "S", "(sqrt(x) + sqrt({k}))*(sqrt(x) - sqrt({k}))", ""),
    ("rationalize-denominator", "S", "1/(sqrt({k} + 1) - sqrt({k}))", ""),
    ("sqrt-perfect-square", "S", "sqrt(x^2 + 2*{k}*x + {k}^2)", "x > 0"),
    ("cube-root-cubed", "S", "(x^(1/3))^3 + {k}", ""),
    # small physics expressions
    ("lorentz-gamma", "F", "{k}*sqrt(c^2 - v^2)/sqrt(1 - v^2/c^2)", "c > 0 && v > 0 && v < c"),
    ("gamma-squared", "S", "(1 - v^2)/sqrt(1 - v^2)^2 + {k}", "v > 0 && v < 1"),
    ("energy-momentum", "S", "(sqrt(p^2 + {k}^2*m^2))^2 - p^2", "m > 0"),
    ("oscillator-energy", "S", "{k}*m*w^2*(cos(w*t)^2 + sin(w*t)^2)/2", ""),
    ("propagator-difference", "S", "(1/(p^2 - m^2) - 1/(p^2 - {k}*m^2))*(p^2 - m^2)*(p^2 - {k}*m^2)", ""),
    ("kinetic-plus-potential", "S", "m*v^2/2 + m*{k}*z - m*(v^2 + 2*{k}*z)/2", ""),
    ("breit-wigner-sum", "S", "(s - M^2)/((s - M^2)^2 + {k}^2*M^2) + {k}*M^2/((s - M^2)^2 + {k}^2*M^2)", ""),
]


def generate():
    import wolfsymb as w
    cases = []
    for id, mode, tpl, assume in CASES:
        variants = []
        for j in range(1, VARIANTS + 1):
            k = K0 + j
            text = tpl.format(k=k)
            variants.append(dict(k=k, ws=text, wl=w.to_mathematica(w.parse(text))))
        wl_assume = ""
        if assume:
            parts = [w.to_mathematica(w.parse(p)) for p in assume.split(" && ")]
            wl_assume = " && ".join(parts)
        syms = sorted({str(s) for v in variants[:1] for s in w.free_symbols(w.parse(v["ws"]))})
        cases.append(dict(id=id, mode=mode, template=tpl, assume=assume, wl_assume=wl_assume,
                          point={s: P[s] for s in syms}, variants=variants))
    INPUT.write_text(json.dumps({"variants": VARIANTS, "k0": K0, "cases": cases}, indent=1) + "\n")
    print(f"{len(cases)} cases -> {INPUT.name}")


# ------------------------------------------------------------------------------------------------ WolfSymb

def _signature(w, r, point):
    from decimal import Decimal
    at = {w.symbols(n)[0]: w.rational(*map(int, v.split("/"))) for n, v in point.items()}
    v = w.evaluate(w.substitute(r, at), backend="arb", digits=30)
    re = getattr(v, "real", v)
    return str(int((Decimal(str(re)) * 10**10).to_integral_value()))


def _warm(w):
    from wolfsymb.simplifyext import memo_clear
    x, y = w.symbols("x y")
    for s, a in (("sin(y)^2 + cos(y)^2 + (y^2 - 4)/(y - 2)", None), ("log(y^2) + exp(log(y))", "y > 0"),
                 ("sqrt(y^2) + 1/(sqrt(3) - 1)", "y > 0"), ("sec(y)^2 - 1", None)):
        w.simplify(w.parse(s), assumptions=a)
        w.full_simplify(w.parse(s), assumptions=a)
    memo_clear()


def run(only=None):
    import warnings
    warnings.simplefilter("ignore")
    import wolfsymb as w
    from wolfsymb.simplifyext import memo_clear
    data = json.loads(INPUT.read_text())
    _warm(w)
    rows = []
    for c in data["cases"]:
        if only and c["id"] not in only:
            continue
        fn = w.simplify if c["mode"] == "S" else w.full_simplify
        assume = [p for p in c["assume"].split(" && ")] if c["assume"] else None
        exprs = [w.parse(v["ws"]) for v in c["variants"]]
        try:
            runs, first = [], None
            for _ in range(3):
                memo_clear()
                per = []
                for e in exprs:
                    t = time.perf_counter()
                    r = fn(e, assumptions=assume)
                    per.append(time.perf_counter() - t)
                    first = first if first is not None else r
                runs.append(statistics.fmean(per))
            rows.append(dict(id=c["id"], mean_first_call_seconds=statistics.median(runs), runs_seconds=runs,
                             result=str(first), leaf_count=w.leaf_count(first),
                             input_leaf_count=w.leaf_count(exprs[0]), signature=_signature(w, first, c["point"])))
        except Exception as ex:  # recorded, never hidden
            rows.append(dict(id=c["id"], error=f"{type(ex).__name__}: {str(ex).splitlines()[0][:200]}"))
        r = rows[-1]
        print(f"{r['id']:28s} {r.get('mean_first_call_seconds', float('nan')) * 1e3:8.3f} ms  "
              f"{str(r.get('result', r.get('error')))[:60]}", flush=True)
    out = dict(schema="wolfsymb-simplify-wave6/1", system="WolfSymb", python=sys.version.split()[0],
               machine=platform.machine(), platform=platform.platform(), results=rows)
    (HERE / os.environ.get("WS_BENCH_OUT", "simplify_wave6_wolfsymb.json")).write_text(
        json.dumps(out, indent=1, default=str) + "\n")


def compare():
    ws = {r["id"]: r for r in json.loads((HERE / os.environ.get("WS_BENCH_OUT", "simplify_wave6_wolfsymb.json")).read_text())["results"]}
    mm = {r["id"]: r for r in json.loads((HERE / "simplify_wave6_mathematica.json").read_text())["results"]}
    rows = []
    for id, a in ws.items():
        b = mm.get(id, {})
        ok = "error" not in a and "mean_first_call_seconds" in b and not b.get("timeout")
        agree = ok and a["signature"] == b.get("signature")
        ratio = b["mean_first_call_seconds"] / a["mean_first_call_seconds"] if ok else None
        rows.append(dict(id=id, wolfsymb_s=a.get("mean_first_call_seconds"), mathematica_s=b.get("mean_first_call_seconds"),
                         speedup=ratio, signatures_agree=agree, wolfsymb_leaf_count=a.get("leaf_count"),
                         mathematica_leaf_count=b.get("leaf_count"), wolfsymb_result=a.get("result"),
                         mathematica_result=b.get("result"), wolfsymb_error=a.get("error"),
                         mathematica_timeout=b.get("timeout", False)))
    (HERE / "simplify_wave6_comparison.json").write_text(json.dumps(dict(results=rows), indent=1, default=str) + "\n")
    print(f"{'case':28s} {'WolfSymb ms':>11s} {'Mathematica ms':>14s} {'speedup':>8s}  agree  leaves WS/MMA")
    for r in rows:
        f = lambda v: f"{v * 1e3:11.3f}" if isinstance(v, float) else f"{'-':>11s}"
        sp = f"{r['speedup']:8.2f}" if r["speedup"] else f"{'-':>8s}"
        print(f"{r['id']:28s} {f(r['wolfsymb_s'])} {f(r['mathematica_s']):>14s} {sp}  {str(r['signatures_agree']):5s}  "
              f"{r['wolfsymb_leaf_count']}/{r['mathematica_leaf_count']}"
              + (f"  WS error: {r['wolfsymb_error']}" if r["wolfsymb_error"] else ""))
    sp = [r["speedup"] for r in rows if r["speedup"] and r["signatures_agree"]]
    if sp:
        lc = [(r["wolfsymb_leaf_count"], r["mathematica_leaf_count"]) for r in rows if r["signatures_agree"]]
        print(f"median speedup over {len(sp)} agreeing cases: {statistics.median(sp):.2f}x; "
              f"faster than Mathematica: {sum(1 for s in sp if s >= 1)}/{len(sp)}; "
              f"leaf count <= Mathematica: {sum(1 for a, b in lc if a <= b)}/{len(lc)}")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "run"
    {"generate": generate, "run": lambda: run(set(sys.argv[2].split(",")) if len(sys.argv) > 2 else None),
     "compare": compare}[cmd]()
