"""Core plan wave 9 (W9-3): definite integrals against Mathematica 15.

    .venv/bin/python tests/benchmarks/definite_wave9.py generate   # writes definite_wave9_inputs.json (both syntaxes)
    .venv/bin/python tests/benchmarks/definite_wave9.py run        # WolfSymb side -> definite_wave9_wolfsymb.json
    (Mathematica side: definite_wave9.wl through Wolfbook on the existing kernel -> definite_wave9_mathematica.json)
    .venv/bin/python tests/benchmarks/definite_wave9.py compare    # -> definite_wave9_comparison.json and a table

Classes: rational functions over the real line, trigonometric rational functions over a period, polynomial times
exponential on [0, oo), Gaussian moments, Beta/Gamma (Euler) integrals, logarithmic and polylogarithmic integrals,
Fourier-type (Jordan's lemma, Dirichlet) integrals and elliptic integrals. The constants are chosen fresh (not used in
earlier benchmarks), because Mathematica caches Integrate results in the kernel.

Timing. WolfSymb: the median of 3 cold calls (every result cache cleared before each: the simplify memo and the
kernel's polynomial memo, the Risch cache, the algebraic-number and zero-test caches), then five warmed batches.
Mathematica: the first call on the fresh input, then five warmed batches calibrated to >= 50 ms (at most 100 calls).
The comparison always uses WolfSymb's cold median (its warmed calls hit its own memo); on the Mathematica side the
warmed median, or the first call when the warmed median is far below it (Mathematica's result cache).

Signature: Round[10^20 Re N[value, 40]] on both sides, which must agree (a fast wrong answer cannot count as a win).
"""
from __future__ import annotations

import json
import os
import platform
import statistics
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
INPUT = HERE / "definite_wave9_inputs.json"
OUT = os.environ.get("WS_BENCH_OUT", "definite_wave9_wolfsymb.json")
MMA = HERE / "definite_wave9_mathematica.json"
COMP = HERE / os.environ.get("WS_BENCH_COMP", "definite_wave9_comparison.json")

# (id, integrand, lower, upper) in WolfSymb syntax; "oo" / "-oo" are the infinities
CASES = [
    # rational functions over the real line (residues)
    ("rat-1/(x^4+3)-R", "1/(x^4 + 3)", "-oo", "oo"),
    ("rat-x^2/(x^6+2)-R", "x^2/(x^6 + 2)", "-oo", "oo"),
    ("rat-1/(x^2+2x+7)^2-R", "1/(x^2 + 2*x + 7)^2", "-oo", "oo"),
    ("rat-(x+5)/((x^2+3)(x^2+7))-R", "(x + 5)/((x^2 + 3)*(x^2 + 7))", "-oo", "oo"),
    ("rat-1/(x^4+7x^2+10)-R", "1/(x^4 + 7*x^2 + 10)", "-oo", "oo"),
    # trigonometric rational functions over a period
    ("trig-1/(7+3cos)-0..2pi", "1/(7 + 3*cos(x))", "0", "2*pi"),
    ("trig-sin^2/(13-12cos)-0..2pi", "sin(x)^2/(13 - 12*cos(x))", "0", "2*pi"),
    ("trig-cos(3x)/(10-6cos)-0..2pi", "cos(3*x)/(10 - 6*cos(x))", "0", "2*pi"),
    ("trig-1/(3+sin)^2-0..2pi", "1/(3 + sin(x))^2", "0", "2*pi"),
    ("trig-sin^4cos^6-0..2pi", "sin(x)^4*cos(x)^6", "0", "2*pi"),
    # polynomial times exponential on [0, oo)
    ("exp-x^5e^(-5x/2)-0..oo", "x^5*exp(-5*x/2)", "0", "oo"),
    ("exp-(x^2+3x+2)e^(-x/3)-0..oo", "(x^2 + 3*x + 2)*exp(-x/3)", "0", "oo"),
    ("exp-x^3e^(-2x)cos(3x)-0..oo", "x^3*exp(-2*x)*cos(3*x)", "0", "oo"),
    ("exp-xe^(-4x)sin(5x)-0..oo", "x*exp(-4*x)*sin(5*x)", "0", "oo"),
    # Gaussian moments
    ("gauss-x^6e^(-3x^2)-R", "x^6*exp(-3*x^2)", "-oo", "oo"),
    ("gauss-e^(-3x^2+5x)-R", "exp(-3*x^2 + 5*x)", "-oo", "oo"),
    ("gauss-x^4e^(-x^2/5)-0..oo", "x^4*exp(-x^2/5)", "0", "oo"),
    ("gauss-e^(-2x^2)cos(3x)-R", "exp(-2*x^2)*cos(3*x)", "-oo", "oo"),
    # Euler Beta and Gamma integrals
    ("beta-x^(5/2)(1-x)^(3/2)-0..1", "x^(5/2)*(1 - x)^(3/2)", "0", "1"),
    ("beta-1/(x^(1/3)(1-x)^(2/3))-0..1", "1/(x^(1/3)*(1 - x)^(2/3))", "0", "1"),
    ("beta-x^(1/4)/(1+x)^3-0..oo", "x^(1/4)/(1 + x)^3", "0", "oo"),
    ("gamma-x^(3/2)e^(-2x)-0..oo", "x^(3/2)*exp(-2*x)", "0", "oo"),
    ("beta-x^4/(1+x^6)-0..oo", "x^4/(1 + x^6)", "0", "oo"),
    ("beta-x^(1/3)/(1+x^2)-0..oo", "x^(1/3)/(1 + x^2)", "0", "oo"),
    # logarithms and polylogarithms
    ("log-log(x)/(4+x^2)-0..oo", "log(x)/(4 + x^2)", "0", "oo"),
    ("log-log(1+x)/(1+x^2)-0..1", "log(1 + x)/(1 + x^2)", "0", "1"),
    ("log-log(x)^2/(1+x^2)-0..oo", "log(x)^2/(1 + x^2)", "0", "oo"),
    ("log-x^3log(x)-0..1", "x^3*log(x)", "0", "1"),
    ("log-log(1-x)/x-0..1", "log(1 - x)/x", "0", "1"),
    ("log-log(1+x)/x-0..1", "log(1 + x)/x", "0", "1"),
    ("log-log(1+2x)/x-0..1/2", "log(1 + 2*x)/x", "0", "1/2"),
    ("log-log(x)/(1-x)-0..1", "log(x)/(1 - x)", "0", "1"),
    ("log-log(x)log(1-x)-0..1", "log(x)*log(1 - x)", "0", "1"),
    ("log-log(1+x^2)/x^2-0..oo", "log(1 + x^2)/x^2", "0", "oo"),
    ("log-log(x)/(1+x)^3-0..oo", "log(x)/(1 + x)^3", "0", "oo"),
    # Fourier type
    ("four-cos(3x)/(x^2+2)-R", "cos(3*x)/(x^2 + 2)", "-oo", "oo"),
    ("four-xsin(2x)/(x^2+5)-R", "x*sin(2*x)/(x^2 + 5)", "-oo", "oo"),
    ("four-sin(2x)^2/x^2-R", "sin(2*x)^2/x^2", "-oo", "oo"),
    ("four-sin(5x)/x-0..oo", "sin(5*x)/x", "0", "oo"),
    ("four-(1-cos(3x))/x^2-0..oo", "(1 - cos(3*x))/x^2", "0", "oo"),
    # elliptic
    ("ell-1/sqrt(1-x^4)-0..1", "1/sqrt(1 - x^4)", "0", "1"),
    ("ell-1/sqrt((1-x^2)(1-x^2/5))-0..1", "1/sqrt((1 - x^2)*(1 - x^2/5))", "0", "1"),
    ("ell-sqrt(1-x^2/3)/sqrt(1-x^2)-0..1", "sqrt(1 - x^2/3)/sqrt(1 - x^2)", "0", "1"),
    ("ell-1/sqrt(1-sin^2/7)-0..pi/2", "1/sqrt(1 - sin(x)^2/7)", "0", "pi/2"),
]


def _bound(s):
    import wolfsymb as w
    return w.oo if s == "oo" else (-w.oo if s == "-oo" else w.parse(s))


def generate():
    import wolfsymb as w
    wl = lambda s: "Infinity" if s == "oo" else ("-Infinity" if s == "-oo" else w.to_mathematica(w.parse(s)))  # noqa: E731
    cases = [dict(id=i, e=e, lo=lo, hi=hi, wl_e=w.to_mathematica(w.parse(e)), wl_lo=wl(lo), wl_hi=wl(hi))
             for i, e, lo, hi in CASES]
    INPUT.write_text(json.dumps({"cases": cases}, indent=1) + "\n")
    print(f"{len(cases)} cases -> {INPUT.name}")


def clear_caches():
    from wolfsymb import algebraic, risch, simplifyext, zerotest
    simplifyext.memo_clear()
    risch._CACHE.clear()
    algebraic._ALGNUM_CACHE.clear()
    algebraic._ENCLOSURE_CACHE.clear()
    zerotest._NZ_CACHE.clear()
    zerotest._PT_CACHE.clear()


def signature(v):
    import wolfsymb as w
    getcontext().prec = 60
    import re
    text = str(w.evaluate(v, backend="arb", digits=40))
    d = Decimal(re.match(r"\s*\(?\s*([-+]?[0-9.]+(?:e[-+]?\d+)?)", text).group(1))   # the real part
    return str(int((d * 10 ** 20).to_integral_value()))


def _time(fn):
    colds = []
    v = None
    for _ in range(3):
        clear_caches()
        t = time.perf_counter()
        v = fn()
        colds.append(time.perf_counter() - t)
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
    return v, colds, samples, reps


def run(only=None):
    import warnings
    import wolfsymb as w
    warnings.simplefilter("ignore")
    x = w.parse("x")
    w.integrate(w.parse("x*exp(-x)"), x, 0, w.oo)              # warm-up: imports, rule tables
    rows = []
    for c in json.loads(INPUT.read_text())["cases"]:
        if only and c["id"] not in only:
            continue
        try:
            e, lo, hi = w.parse(c["e"]), _bound(c["lo"]), _bound(c["hi"])
            v, colds, samples, reps = _time(lambda: w.integrate(e, x, lo, hi))
            rows.append(dict(id=c["id"], cold_seconds=statistics.median(colds), cold_samples=colds,
                             samples_seconds=samples, median_seconds=statistics.median(samples),
                             batch_repetitions=reps, signature=signature(v), value=str(v)))
        except Exception as ex:  # recorded, never hidden
            rows.append(dict(id=c["id"], error=f"{type(ex).__name__}: {str(ex).splitlines()[0][:200]}"))
        r = rows[-1]
        print(f"{r['id']:38s} {r.get('cold_seconds', float('nan')) * 1e3:9.3f} ms  "
              f"{str(r.get('value', r.get('error')))[:70]}", flush=True)
    out = HERE / OUT
    if only and out.exists():
        old = {r["id"]: r for r in json.loads(out.read_text())["results"]}
        old.update({r["id"]: r for r in rows})
        rows = [old[c["id"]] for c in json.loads(INPUT.read_text())["cases"] if c["id"] in old]
    doc = dict(schema="wolfsymb-definite-wave9/1", system="WolfSymb", python=sys.version.split()[0],
               machine=platform.machine(), platform=platform.platform(), results=rows)
    out.write_text(json.dumps(doc, indent=1, default=str) + "\n")


def compare():
    ws = {r["id"]: r for r in json.loads((HERE / OUT).read_text())["results"]}
    mm = {r["id"]: r for r in json.loads(MMA.read_text())["results"]}
    rows = []
    for id, a in ws.items():
        b = mm.get(id, {})
        ok = "error" not in a and "median_seconds" in b and not b.get("timeout")
        agree = ok and str(a["signature"]) == str(b.get("signature"))
        cached = ok and b["median_seconds"] < b["first_seconds"] / 5
        ws_s = a.get("cold_seconds") if ok else None          # WolfSymb: always cold (its own caches cleared)
        mm_s, how = (b["first_seconds"], "first") if cached else ((b.get("median_seconds"), "warm") if ok else (None, None))
        ratio = mm_s / ws_s if ok and ws_s else None
        rows.append(dict(id=id, timing=how, wolfsymb_s=ws_s, mathematica_s=mm_s, speedup=ratio, signatures_agree=agree,
                         wolfsymb_error=a.get("error"), wolfsymb_signature=a.get("signature"),
                         mathematica_signature=b.get("signature"), wolfsymb_value=a.get("value"),
                         mathematica_value=b.get("value")))
    COMP.write_text(json.dumps(dict(results=rows), indent=1, default=str) + "\n")
    print(f"{'case':38s} {'WolfSymb s':>11s} {'Mathematica s':>13s} {'speedup':>8s}  agree")
    for r in rows:
        f = lambda v: f"{v:11.6f}" if isinstance(v, float) else f"{'-':>11s}"   # noqa: E731
        sp = f"{r['speedup']:8.2f}" if r["speedup"] else f"{'-':>8s}"
        print(f"{r['id']:38s} {f(r['wolfsymb_s'])} {f(r['mathematica_s']):>13s} {sp}  {r['signatures_agree']} {r['timing'] or ''}"
              + (f"  WS error: {r['wolfsymb_error']}" if r["wolfsymb_error"] else ""))
    sp = [r["speedup"] for r in rows if r["speedup"] and r["signatures_agree"]]
    if sp:
        print(f"median speedup over {len(sp)} agreeing cases: {statistics.median(sp):.2f}x; slower than Mathematica: "
              f"{sum(1 for s in sp if s < 1)}; disagreeing: {sum(1 for r in rows if not r['signatures_agree'])}")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "run"
    {"generate": generate, "run": lambda: run(set(sys.argv[2].split(",")) if len(sys.argv) > 2 else None),
     "compare": compare}[cmd]()
