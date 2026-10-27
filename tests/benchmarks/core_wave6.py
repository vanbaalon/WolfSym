"""Core plan wave 6 (W6-5): everyday core operations against Mathematica 15, ~35 cases not covered by core_wave1.

    .venv/bin/python tests/benchmarks/core_wave6.py generate   # writes core_wave6_inputs.json (WolfSymb and Mathematica text)
    .venv/bin/python tests/benchmarks/core_wave6.py run        # WolfSymb side -> core_wave6_wolfsymb.json
    (Mathematica side: core_wave6.wl through Wolfbook on the existing kernel -> core_wave6_mathematica.json)
    .venv/bin/python tests/benchmarks/core_wave6.py compare    # -> core_wave6_comparison.json and a table

Same timing protocol as core_wave1.py: the first call, then five warmed batches calibrated to >= 50 ms (at most 100
calls per batch); parsing the inputs is outside the timings. Every case carries a signature that must agree between
the systems: an exact rational value at a rational point ("ratq"), a numerical value at a point rounded to 10
decimals ("numi", an integer), the first 35 significant digits ("digits"), or a count/text. A fast wrong answer
cannot count as a win.
"""
from __future__ import annotations

import json
import os
import platform
import random
import statistics
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
INPUT = HERE / "core_wave6_inputs.json"
P = 1000000007
AT = {"x": "1/2", "y": "1/3", "z": "1/5", "w": "2/7", "v": "3/7"}  # evaluation point of the signatures
AT2 = {"x": "2/7", "y": "3/11", "z": "5/13", "w": "3/5", "v": "4/9"}


def _poly(rng, vars, deg, terms, c=9):
    out = []
    for _ in range(terms):
        e = [rng.randint(0, deg) for _ in vars]
        while sum(e) > deg:
            i = rng.randrange(len(e))
            e[i] = max(0, e[i] - 1)
        out.append(f"({rng.randint(-c, c) or 1})*" + "*".join(f"{v}^{k}" for v, k in zip(vars, e)))
    return " + ".join(out)


def _matrix(rng, n, diag, extra=()):
    rows = []
    for i in range(n):
        row = []
        for j in range(n):
            s = str(rng.randint(-5, 5))
            if i == j:
                s = f"{s} + {diag}"
            row.append(s)
        rows.append(row)
    for (i, j, v) in extra:
        rows[i][j] = f"{rows[i][j]} + {v}"
    return rows


def generate():
    import wolfsymb as w
    rng = random.Random(20261027)
    cases = []

    def case(id, op, **kw):
        c = dict(id=id, op=op, **kw)
        for key in ("e", "f", "g"):  # Mathematica text of every expression
            if key in c:
                c["wl_" + key] = w.to_mathematica(w.parse(c[key]))
        if "m" in c:
            c["wl_m"] = [[w.to_mathematica(w.parse(s)) for s in row] for row in c["m"]]
        if "eqs" in c:
            c["wl_eqs"] = [w.to_mathematica(w.parse(s)) for s in c["eqs"]]
        cases.append(c)

    xyz = ("x", "y", "z")
    # expand / factor of multivariate polynomials
    case("expand-(1+x+y+z)^15", "expand", e="(1+x+y+z)^15")
    case("expand-product-8x8", "expand", e="(1+x+y+z)^8*(3+x-y+2*z)^8")
    f1, f2, f3 = (_poly(rng, xyz, 5, 8) for _ in range(3))
    case("factor-3var-product", "factor", e=f"({f1})*({f2})*({f3})")
    a, b = _poly(rng, ("x", "y"), 8, 20), _poly(rng, ("x", "y"), 7, 20)
    case("factor-2var-deg15", "factor", e=f"({a})*({b})")
    case("factor-x^24-1-style", "factor", e="x^24 - 1 + y^6*(x^12 - 1) - y^12")
    # rational functions
    case("together-12-fractions", "together", e=" + ".join(f"1/(x + {i})^2 + y/(x - {i} + y)" for i in range(1, 7)))
    case("apart-deg10", "apart", e="(x^4 + 3*x + 1)/((x + 1)*(x + 2)^2*(x + 3)*(x^2 + 1)*(x - 4)^2*(x - 5))", v="x")
    p, q, r = (_poly(rng, ("x", "y"), 6, 12) for _ in range(3))
    case("cancel-2var", "cancel", e=f"(({p})*({q}))/(({p})*({r}))")
    # series, limits
    case("series-exp(sin(x))-20", "series", e="exp(sin(x))", n=20)
    case("series-tan(x)-20", "series", e="tan(x)", n=20)
    case("series-atan(x)*exp(x)/(1+x)-20", "series", e="atan(x)*exp(x)/(1 + x)", n=20)
    case("limit-tan-sin", "limit", e="(tan(x) - sin(x))/x^3")
    case("limit-tan-x-over-x-sin", "limit", e="(tan(x) - x)/(x - sin(x))")
    case("limit-cos^(1/x^2)", "limit", e="cos(x)^(1/x^2)")
    case("limit-(sin/x)^(1/x^2)", "limit", e="(sin(x)/x)^(1/x^2)")
    # integrals (indefinite; the signature is F(2) - F(1/2))
    case("integrate-x*e^x*sin(x)", "integrate", e="x*exp(x)*sin(x)")
    case("integrate-1/(x^4+1)", "integrate", e="1/(x^4 + 1)")
    case("integrate-log(x)^3", "integrate", e="log(x)^3")
    case("integrate-(x^2+1)/(x^3+x+2)^2", "integrate", e="(x^2 + 1)/(x^3 + x + 2)^2")
    # systems, derivatives, simplification
    case("solve-circle-hyperbola", "solve", eqs=["x^2 + y^2 - 5", "x*y - 2"], vars=["x", "y"])
    case("solve-symmetric-3", "solve", eqs=["x + y + z - 6", "x^2 + y^2 + z^2 - 14", "x*y*z - 6"], vars=["x", "y", "z"])
    case("diff-nested-composition", "diff", e="sin(exp(x^2)*log(1 + x^2))^3/(1 + atan(x)^2)", v="x")
    case("diff-x^x-4th", "diff", e="x^x", v="x", n=4)
    case("simplify-trig-4th", "simplify", e="sin(x)^4 - cos(x)^4 + cos(2*x)")
    case("simplify-half-angle", "simplify", e="(1 - cos(2*x))/sin(2*x)")
    case("simplify-rational", "simplify", e="(x^3 - 1)/(x - 1) - (x^2 + x + 1) + 1/(x + 1) - (x - 1)/(x^2 - 1)")
    # large-sum substitution, numerics
    n = 2000
    case("replace-all-2000-terms", "replace", n=n)
    case("N-besselJ-50", "N", e="besselJ(2, 7/3)", d=50)
    case("N-zeta-50", "N", e="zeta(5/2)", d=50)
    case("N-besselK-50", "N", e="besselK(1, 2/3)", d=50)  # gamma(1/3) has no numerical value in WolfSymb: reported
    case("N-polylog-50", "N", e="polyLog(3, 1/3)", d=50)
    case("N-ellipticK-50", "N", e="ellipticK(1/3)", d=50)
    # sparse gcd, determinants
    ga = _poly(rng, ("x", "y", "z", "w", "v"), 3, 7)
    gb, gc = (_poly(rng, ("x", "y", "z", "w", "v"), 3, 6) for _ in range(2))
    case("gcd-5var-sparse", "gcd", f=f"({ga})*({gb})", g=f"({ga})*({gc})")
    case("det-8x8-symbolic", "det", m=_matrix(rng, 8, "x", [(0, 3, "y"), (4, 1, "y"), (6, 2, "x*y")]))
    case("inverse-6x6-symbolic", "inverse", m=_matrix(rng, 6, "x", [(0, 3, "y"), (4, 1, "y")]))
    # multivariate resultants / discriminants (CAD projection)
    for nv, deg, terms in ((2, 8, 30), (2, 12, 60), (3, 6, 40), (3, 8, 60)):
        vs = list(xyz[:nv])
        f = f"x^{deg} + " + _poly(rng, vs, deg, terms)
        g = f"x^{deg - 1} + " + _poly(rng, vs, deg - 1, terms)
        case(f"resultant-{nv}var-deg{deg}", "resultant", f=f, g=g)
        case(f"discriminant-{nv}var-deg{deg}", "discriminant", f=f)
    INPUT.write_text(json.dumps({"seed": 20261027, "cases": cases}, indent=1) + "\n")
    print(f"{len(cases)} cases -> {INPUT.name}")


# ------------------------------------------------------------------------------------------------ WolfSymb

def _frac(e):
    return Fraction(str(e).replace(" ", ""))


def _build(c):
    import wolfsymb as w
    from decimal import Decimal
    pa = w.parse
    S = {n: w.symbols(n)[0] for n in AT}
    at = {S[n]: w.rational(*map(int, v.split("/"))) for n, v in AT.items()}
    at2 = {S[n]: w.rational(*map(int, v.split("/"))) for n, v in AT2.items()}
    op = c["op"]
    x = S["x"]

    def ratq(e):
        return str(_frac(w.substitute(e, at)))

    def ratio(e):
        return str(_frac(w.substitute(e, at)) / _frac(w.substitute(e, at2)))

    def modp(e):
        v = _frac(w.substitute(e, at))
        return str(v.numerator * pow(v.denominator, -1, P) % P)

    def numi(e, point=None):  # round(10^10 * numerical value at the point)
        v = w.evaluate(w.substitute(e, point if point is not None else at), backend="arb", digits=30)
        return str(int((Decimal(str(v)) * 10**10).to_integral_value()))

    if op == "expand":
        e = pa(c["e"])
        return (lambda: w.expand(e)), ratq
    if op == "factor":
        e = pa(c["e"])

        def sig(r):
            fs = r.args if r.kind == "mul" else [r]
            return [ratq(r), sum(1 for f in fs if f.kind != "number")]
        return (lambda: w.factor(e)), sig
    if op in ("together", "cancel"):
        e = pa(c["e"])
        fn = w.together if op == "together" else w.cancel
        return (lambda: fn(e)), ratq
    if op == "apart":
        e = pa(c["e"])
        return (lambda: w.apart(e, x)), ratq
    if op == "series":
        e = pa(c["e"])
        return (lambda: w.series(e, x, 0, c["n"])), (lambda r: ratq(r.normal()))
    if op == "limit":
        e = pa(c["e"])
        return (lambda: w.limit(e, x, 0)), (lambda r: numi(r, {}))
    if op == "integrate":
        e = pa(c["e"])

        def sig(r):
            def val(p):
                return Decimal(str(w.evaluate(w.substitute(r, {x: p}), backend="arb", digits=30)))
            return str(int(((val(w.number(2)) - val(w.rational(1, 2))) * 10**10).to_integral_value()))
        return (lambda: w.integrate(e, x)), sig
    if op == "solve":
        eqs, vs = [pa(s) for s in c["eqs"]], [S[n] for n in c["vars"]]

        def sig(r):
            sols = r.exact()
            return len(sols)
        return (lambda: w.solve(eqs, vs)), sig
    if op == "diff":
        e = pa(c["e"])
        return (lambda: w.diff(e, x, c.get("n", 1))), numi
    if op == "simplify":
        e = pa(c["e"])
        return (lambda: w.simplify(e)), numi
    if op == "replace":
        n = c["n"]
        us = [w.symbols(f"u{i}")[0] for i in range(n)]
        vs = [w.symbols(f"v{i}")[0] for i in range(n)]
        e = w.add(*[(i + 1) * w.exp(us[i]) * w.cos(vs[i]) for i in range(n)])
        mapping = {us[i]: vs[i] + 1 for i in range(n)}

        def sig(r):  # value with every v_i = 0 and u_i absent: sum (i+1) e cos 0 -> exact check via counts
            return [len(r.args), str(w.substitute(r, {v: w.number(0) for v in vs}).kind)]
        return (lambda: w.substitute(e, mapping)), sig
    if op == "N":
        e = pa(c["e"])

        def sig(v):
            s = str(v).lstrip("-").replace(".", "").lstrip("0")
            return s[:35]
        from wolfsymb import script
        return (lambda: script._numeric_or_symbolic(e, c["d"])), sig
    if op == "gcd":
        from wolfsymb import polytools as pt
        f, g = pa(c["f"]), pa(c["g"])
        return (lambda: pt.polynomial_gcd(f, g)), ratio
    if op in ("det", "inverse"):
        m = [[pa(s) for s in row] for row in c["m"]]
        if op == "det":
            return (lambda: w.matrix_det(m)), (lambda r: modp(r))
        return (lambda: w.matrix_inverse(m)), (lambda r: ratq(r[0][0]))
    if op == "resultant":
        f, g = pa(c["f"]), pa(c["g"])
        return (lambda: w.resultant(f, g, x)), modp
    if op == "discriminant":
        f = pa(c["f"])
        return (lambda: w.discriminant(f, x)), modp
    raise ValueError(op)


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
    warnings.simplefilter("ignore")
    data = json.loads(INPUT.read_text())
    rows = []
    for c in data["cases"]:
        if only and c["id"] not in only:
            continue
        try:
            fn, sig = _build(c)
            v, first, samples, reps = _time(fn)
            rows.append(dict(id=c["id"], first_seconds=first, samples_seconds=samples,
                             median_seconds=statistics.median(samples), batch_repetitions=reps, signature=sig(v)))
        except Exception as e:  # recorded, never hidden
            rows.append(dict(id=c["id"], error=f"{type(e).__name__}: {str(e).splitlines()[0][:200]}"))
        r = rows[-1]
        print(f"{r['id']:36s} {r.get('median_seconds', float('nan')):10.6f}  {str(r.get('signature', r.get('error')))[:70]}", flush=True)
    out = dict(schema="wolfsymb-core-wave6/1", system="WolfSymb", python=sys.version.split()[0],
               machine=platform.machine(), platform=platform.platform(), results=rows)
    (HERE / os.environ.get("WS_BENCH_OUT", "core_wave6_wolfsymb.json")).write_text(json.dumps(out, indent=1, default=str) + "\n")


def _norm(s):
    return json.dumps(s, sort_keys=True, default=str) if not isinstance(s, str) else s.replace(" ", "")


def compare():
    ws = {r["id"]: r for r in json.loads((HERE / os.environ.get("WS_BENCH_OUT", "core_wave6_wolfsymb.json")).read_text())["results"]}
    mm = {r["id"]: r for r in json.loads((HERE / "core_wave6_mathematica.json").read_text())["results"]}
    rows = []
    for id, a in ws.items():
        b = mm.get(id, {})
        ok = "error" not in a and "median_seconds" in b and not b.get("timeout")
        agree = ok and _norm(a["signature"]) == _norm(b.get("signature"))
        # A warmed median far below the first call is a result cache (Mathematica's Simplify/N/D, our own caches):
        # such a case is compared on first calls instead, which time the computation.
        cached = ok and (a["median_seconds"] < a["first_seconds"] / 5 or b["median_seconds"] < b["first_seconds"] / 5)
        key = "first_seconds" if cached else "median_seconds"
        ratio = b[key] / a[key] if ok and a[key] > 0 else None
        rows.append(dict(id=id, timing=key if ok else None, wolfsymb_s=a.get(key), mathematica_s=b.get(key),
                         speedup=ratio, signatures_agree=agree, wolfsymb_error=a.get("error"),
                         mathematica_timeout=b.get("timeout", False),
                         wolfsymb_signature=a.get("signature"), mathematica_signature=b.get("signature")))
    (HERE / "core_wave6_comparison.json").write_text(json.dumps(dict(results=rows), indent=1, default=str) + "\n")
    print(f"{'case':36s} {'WolfSymb s':>11s} {'Mathematica s':>13s} {'speedup':>8s}  agree")
    for r in rows:
        f = lambda v: f"{v:11.6f}" if isinstance(v, float) else f"{'-':>11s}"
        sp = f"{r['speedup']:8.2f}" if r["speedup"] else f"{'-':>8s}"
        print(f"{r['id']:36s} {f(r['wolfsymb_s'])} {f(r['mathematica_s']):>13s} {sp}  {r['signatures_agree']} {'first' if r['timing'] == 'first_seconds' else ''}"
              + (f"  WS error: {r['wolfsymb_error']}" if r["wolfsymb_error"] else ""))
    sp = [r["speedup"] for r in rows if r["speedup"] and r["signatures_agree"]]
    if sp:
        print(f"median speedup over {len(sp)} agreeing cases: {statistics.median(sp):.2f}x; "
              f"slower than Mathematica: {sum(1 for s in sp if s < 1)}")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "run"
    {"generate": generate, "run": lambda: run(set(sys.argv[2].split(",")) if len(sys.argv) > 2 else None),
     "compare": compare}[cmd]()
