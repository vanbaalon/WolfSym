"""Core plan wave 6 (W6-6): everyday indefinite integrals against Mathematica 15.

    .venv/bin/python tests/benchmarks/integrate_wave6.py generate   # writes integrate_wave6_inputs.json (both syntaxes)
    .venv/bin/python tests/benchmarks/integrate_wave6.py run        # WolfSymb side -> integrate_wave6_wolfsymb.json
    (Mathematica side: integrate_wave6.wl through Wolfbook on the existing kernel -> integrate_wave6_mathematica.json)
    .venv/bin/python tests/benchmarks/integrate_wave6.py compare    # -> integrate_wave6_comparison.json and a table

Same protocol as core_wave6.py (the first call, then five warmed batches calibrated to >= 50 ms, at most 100 calls per
batch; parsing outside the timings) and the same signature: round(10^10 (F(2) - F(1/2))) from the antiderivative F,
which must agree between the systems, so a fast wrong answer cannot count as a win. Cases whose warmed median is far
below the first call (a result cache) are compared on first calls, as in core_wave6.py. `run` takes an optional
comma-separated list of case ids.
"""
from __future__ import annotations

import json
import os
import platform
import statistics
import sys
import time
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
INPUT = HERE / "integrate_wave6_inputs.json"
OUT = os.environ.get("WS_BENCH_OUT", "integrate_wave6_wolfsymb.json")

CASES = [
    ("x^2*e^(3x)", "x^2*exp(3*x)"),
    ("x^3*e^x", "x^3*exp(x)"),
    ("e^(2x)*cos(3x)", "exp(2*x)*cos(3*x)"),
    ("x^2*sin(x)", "x^2*sin(x)"),
    ("x^3*log(x)", "x^3*log(x)"),
    ("x*log(x)^2", "x*log(x)^2"),
    ("sin(x)^2*cos(x)^2", "sin(x)^2*cos(x)^2"),
    ("1/(x^2+4x+13)", "1/(x^2 + 4*x + 13)"),
    ("(3x+2)/((x+1)(x+3))", "(3*x + 2)/((x + 1)*(x + 3))"),
    ("x/(x^2+1)^3", "x/(x^2 + 1)^3"),
    ("x*e^(-x^2)", "x*exp(-x^2)"),
    ("atan(x)", "atan(x)"),
    ("e^x/(1+e^x)", "exp(x)/(1 + exp(x))"),
    ("1/sqrt(x^2+1)", "1/sqrt(x^2 + 1)"),
    ("x*sqrt(x+1)", "x*sqrt(x + 1)"),
    # W6-9: trig powers, quadratic radicals, polynomial times inverse functions
    ("sin(x)^4", "sin(x)^4"),
    ("cos(x)^3", "cos(x)^3"),
    ("sin(x)^3*cos(x)^2", "sin(x)^3*cos(x)^2"),
    ("sin(x)*cos(2x)", "sin(x)*cos(2*x)"),
    ("sinh(x)^2*cosh(x)", "sinh(x)^2*cosh(x)"),
    ("x/sqrt(x^2+2x+5)", "x/sqrt(x^2 + 2*x + 5)"),
    ("sqrt(x^2+4x+9)", "sqrt(x^2 + 4*x + 9)"),
    ("1/(x*sqrt(x^2+1))", "1/(x*sqrt(x^2 + 1))"),
    ("x*atan(x)", "x*atan(x)"),
    ("x^2*atan(2x+1)", "x^2*atan(2*x + 1)"),
    ("x*asin(x/4)", "x*asin(x/4)"),
    ("x*asinh(x)", "x*asinh(x)"),
    ("x*log(x+1)", "x*log(x + 1)"),
    ("atanh(x/4)", "atanh(x/4)"),
]


def generate():
    import wolfsymb as w
    cases = [dict(id="integrate-" + n, e=e, wl_e=w.to_mathematica(w.parse(e))) for n, e in CASES]
    INPUT.write_text(json.dumps({"cases": cases}, indent=1) + "\n")
    print(f"{len(cases)} cases -> {INPUT.name}")


def _time(fn):
    t = time.perf_counter()
    v = fn()
    first = time.perf_counter() - t
    reps = 1
    while True:
        t = time.perf_counter()
        for _ in range(reps):
            fn()
        dt = time.perf_counter() - t
        if dt >= 0.05 or reps >= 100:
            break
        reps = min(100, 2 * reps)
    samples = []
    for _ in range(5):
        t = time.perf_counter()
        for _ in range(reps):
            fn()
        samples.append((time.perf_counter() - t) / reps)
    return v, first, samples, reps


def run(only=None):
    import warnings
    import wolfsymb as w
    warnings.simplefilter("ignore")
    x = w.parse("x")
    rows = []
    for c in json.loads(INPUT.read_text())["cases"]:
        if only and c["id"] not in only:
            continue
        try:
            e = w.parse(c["e"])

            def sig(r):
                def val(p):
                    return Decimal(str(w.evaluate(w.substitute(r, {x: p}), backend="arb", digits=30)))
                return str(int(((val(w.number(2)) - val(w.rational(1, 2))) * 10**10).to_integral_value()))
            v, first, samples, reps = _time(lambda: w.integrate(e, x))
            rows.append(dict(id=c["id"], first_seconds=first, samples_seconds=samples,
                             median_seconds=statistics.median(samples), batch_repetitions=reps, signature=sig(v)))
        except Exception as ex:  # recorded, never hidden
            rows.append(dict(id=c["id"], error=f"{type(ex).__name__}: {str(ex).splitlines()[0][:200]}"))
        r = rows[-1]
        print(f"{r['id']:34s} {r.get('median_seconds', float('nan')):10.6f}  {str(r.get('signature', r.get('error')))[:70]}", flush=True)
    out = dict(schema="wolfsymb-integrate-wave6/1", system="WolfSymb", python=sys.version.split()[0],
               machine=platform.machine(), platform=platform.platform(), results=rows)
    (HERE / OUT).write_text(json.dumps(out, indent=1, default=str) + "\n")


def compare():
    ws = {r["id"]: r for r in json.loads((HERE / OUT).read_text())["results"]}
    mm = {r["id"]: r for r in json.loads((HERE / "integrate_wave6_mathematica.json").read_text())["results"]}
    rows = []
    for id, a in ws.items():
        b = mm.get(id, {})
        ok = "error" not in a and "median_seconds" in b and not b.get("timeout")
        agree = ok and str(a["signature"]) == str(b.get("signature"))
        cached = ok and (a["median_seconds"] < a["first_seconds"] / 5 or b["median_seconds"] < b["first_seconds"] / 5)
        key = "first_seconds" if cached else "median_seconds"
        ratio = b[key] / a[key] if ok and a[key] > 0 else None
        rows.append(dict(id=id, timing=key if ok else None, wolfsymb_s=a.get(key), mathematica_s=b.get(key), speedup=ratio,
                         signatures_agree=agree, wolfsymb_error=a.get("error"), wolfsymb_signature=a.get("signature"),
                         mathematica_signature=b.get("signature")))
    (HERE / "integrate_wave6_comparison.json").write_text(json.dumps(dict(results=rows), indent=1, default=str) + "\n")
    print(f"{'case':34s} {'WolfSymb s':>11s} {'Mathematica s':>13s} {'speedup':>8s}  agree")
    for r in rows:
        f = lambda v: f"{v:11.6f}" if isinstance(v, float) else f"{'-':>11s}"
        sp = f"{r['speedup']:8.2f}" if r["speedup"] else f"{'-':>8s}"
        print(f"{r['id']:34s} {f(r['wolfsymb_s'])} {f(r['mathematica_s']):>13s} {sp}  {r['signatures_agree']} "
              f"{'first' if r['timing'] == 'first_seconds' else ''}" + (f"  WS error: {r['wolfsymb_error']}" if r["wolfsymb_error"] else ""))
    sp = [r["speedup"] for r in rows if r["speedup"] and r["signatures_agree"]]
    if sp:
        print(f"median speedup over {len(sp)} agreeing cases: {statistics.median(sp):.2f}x; slower than Mathematica: "
              f"{sum(1 for s in sp if s < 1)}")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "run"
    {"generate": generate, "run": lambda: run(set(sys.argv[2].split(",")) if len(sys.argv) > 2 else None),
     "compare": compare}[cmd]()
