"""Core plan wave 7 (W7-1): everyday operations in areas no earlier benchmark covers, against Mathematica 15.

    .venv/bin/python tests/benchmarks/core_wave7.py generate   # writes core_wave7_inputs.json (WolfSymb and Mathematica text)
    .venv/bin/python tests/benchmarks/core_wave7.py run [ids]  # WolfSymb side -> core_wave7_wolfsymb.json
    (Mathematica side: core_wave7.wl through Wolfbook on the existing kernel -> core_wave7_mathematica.json)
    .venv/bin/python tests/benchmarks/core_wave7.py compare    # -> core_wave7_comparison.json and a table

Areas: Sum/Product closed forms, definite Integrate, Limit (at infinity, sequences, with parameters), Solve with
parameters and radicals, Series at singular points, RSolve, exact eigenvalues/eigenvectors/determinants, N and D of
special functions, Together/Apart/Factor, Expand/TrigExpand/TrigReduce, PolynomialReduce/GroebnerBasis, Resultant,
MinimalPolynomial/RootReduce.

Same timing protocol as core_wave6.py: the first call, then five warmed batches calibrated to >= 50 ms (at most 100
calls per batch); parsing the inputs is outside the timings. Every case carries a signature that must agree between
the systems: a numerical value at a rational point rounded to 10 decimals ("numi", an integer), an exact rational
value ("ratq"), sorted numerical roots, the first 25 significant digits, or a count. A fast wrong answer cannot count
as a win. A warmed median far below the first call is a result cache: such a case is compared on first calls.
Arguments of the cached rows (N, D) are seeded random rationals, so neither system has seen them before.
"""
from __future__ import annotations

import json
import os
import platform
import random
import re
import statistics
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
INPUT = HERE / "core_wave7_inputs.json"
AT = {"x": "1/3", "y": "2/7", "z": "3/5", "a": "3/2", "b": "5/7", "c": "2/5", "m": "5", "n": "7", "t": "4/3"}
SERIES_AT = "1/1000"  # series signatures: value of the truncated series here (the truncation error is < 1e-15)
WL_FIX = [(r"\bgamma\[", "Gamma["), (r"\bfactorial\[", "Factorial["), (r"\bbinomial\[", "Binomial["), (r"\bpochhammer\[", "Pochhammer["),
          (r"\blambertW\[", "ProductLog["), (r"\blogGamma\[", "LogGamma["), (r"\boo\b", "Infinity")]


def _wl(w, text):
    s = w.to_mathematica(w.parse(text))
    for pat, rep in WL_FIX:
        s = re.sub(pat, rep, s)
    return s


def generate():
    import wolfsymb as w
    rng = random.Random(20261027)
    cases = []

    def case(id, op, **kw):
        c = dict(id=id, op=op, **kw)
        for key in ("e", "f", "g", "lo", "hi", "pt", "rec"):
            if key in c and isinstance(c[key], str):
                c["wl_" + key] = _wl(w, c[key])
        if "ics" in c:
            c["wl_ics"] = [_wl(w, s) for s in c["ics"]]
        if "m" in c:
            c["wl_m"] = [[_wl(w, s) for s in row] for row in c["m"]]
        if "eqs" in c:
            c["wl_eqs"] = [_wl(w, s) for s in c["eqs"]]
        if "polys" in c:
            c["wl_polys"] = [_wl(w, s) for s in c["polys"]]
        cases.append(c)

    def rq(lo=1, hi=9, den=(2, 3, 4, 5, 7, 11, 13)):  # a seeded random rational
        d = rng.choice(den)
        return f"{rng.randint(lo * d, hi * d)}/{d}" if d > 1 else str(rng.randint(lo, hi))

    # ---- Sum and Product, closed forms (numerical signature at the point AT)
    for id, f, lo, hi in [
        ("sum-1/(k(k+1)(k+2))-n", "1/(k*(k+1)*(k+2))", "1", "n"),
        ("sum-k^4-n", "k^4", "1", "n"),
        ("sum-k*2^k-n", "k*2^k", "0", "n"),
        ("sum-binomial(n,k)^2", "binomial(n,k)^2", "0", "n"),
        ("sum-k*k!-n", "k*factorial(k)", "1", "n"),
        ("sum-1/k^2-oo", "1/k^2", "1", "oo"),
        ("sum-(-1)^k/(2k+1)-oo", "(-1)^k/(2*k+1)", "0", "oo"),
        ("sum-k^2/2^k-oo", "k^2/2^k", "1", "oo"),
        ("sum-x^k/k!-oo", "x^k/factorial(k)", "0", "oo"),
        ("sum-1/binomial(2k,k)-oo", "1/binomial(2*k,k)", "1", "oo"),
        ("sum-1/(k^2(k+1)^2)-oo", "1/(k^2*(k+1)^2)", "1", "oo"),
        ("sum-k^2*x^k-oo", "k^2*x^k", "0", "oo"),
        ("sum-1/(k^2+a^2)-oo", "1/(k^2+a^2)", "1", "oo"),
        ("sum-gamma-ratio-3F2", "pochhammer(1/2,k)*pochhammer(1/3,k)/(pochhammer(5/4,k)*factorial(k))*x^k", "0", "oo"),
    ]:
        case(id, "sum", e=f, lo=lo, hi=hi)
    for id, f, lo, hi in [
        ("prod-(k+a)/(k+b)-n", "(k+a)/(k+b)", "1", "n"),
        ("prod-(2k-1)-n", "2*k-1", "1", "n"),
        ("prod-1-1/k^2-oo", "1-1/k^2", "2", "oo"),
        ("prod-(1+1/k^2)-oo", "1+1/k^2", "1", "oo"),
    ]:
        case(id, "product", e=f, lo=lo, hi=hi)

    # ---- definite Integrate (numerical signature at AT)
    c1 = rng.randint(2, 6)
    for id, f, lo, hi in [
        ("int-1/(1+x^2)^3-R", "1/(1+x^2)^3", "-oo", "oo"),
        ("int-x^2/(x^4+x^2+1)-0..oo", "x^2/(x^4+x^2+1)", "0", "oo"),
        ("int-1/(5+4cos(x))-0..2pi", "1/(5+4*cos(x))", "0", "2*pi"),
        ("int-cos(x)^4-0..2pi", "cos(x)^4", "0", "2*pi"),
        (f"int-x^3*exp(-{c1}x)-0..oo", f"x^3*exp(-{c1}*x)", "0", "oo"),
        ("int-x^4*exp(-x^2)-R", "x^4*exp(-x^2)", "-oo", "oo"),
        ("int-sqrt(x)*(1-x)^(1/3)-0..1", "sqrt(x)*(1-x)^(1/3)", "0", "1"),
        ("int-x^3*(1-x)^4-0..1", "x^3*(1-x)^4", "0", "1"),
        ("int-log(x)/(1+x)^2-0..oo", "log(x)/(1+x)^2", "0", "oo"),
        ("int-sin(x)/x-0..oo", "sin(x)/x", "0", "oo"),
        ("int-exp(-x)*sin(x)-0..oo", "exp(-x)*sin(x)", "0", "oo"),
        ("int-x^m*exp(-a*x)-0..oo", "x^m*exp(-a*x)", "0", "oo"),
        ("int-1/(x^2+a^2)-R", "1/(x^2+a^2)", "-oo", "oo"),
        ("int-log(1+x)/x-0..1", "log(1+x)/x", "0", "1"),
    ]:
        case(id, "integrate", e=f, lo=lo, hi=hi)

    # ---- Limit: at infinity, sequences, with parameters (numerical signature at AT)
    for id, f, v, pt in [
        ("limit-(1+a/x)^(b*x)-oo", "(1+a/x)^(b*x)", "x", "oo"),
        ("limit-sqrt(x^2+x)-x-oo", "sqrt(x^2+x)-x", "x", "oo"),
        ("limit-x*log((x+1)/x)-oo", "x*log((x+1)/x)", "x", "oo"),
        ("limit-seq-n!^(1/n)/n", "factorial(n)^(1/n)/n", "n", "oo"),
        ("limit-seq-gamma(n+1/2)/(gamma(n)sqrt(n))", "Gamma(n+1/2)/(Gamma(n)*sqrt(n))", "n", "oo"),
        ("limit-seq-(2^n+3^n)^(1/n)", "(2^n+3^n)^(1/n)", "n", "oo"),
        ("limit-seq-n*(n^(1/n)-1)/log(n)", "n*(n^(1/n)-1)/log(n)", "n", "oo"),
        ("limit-seq-(1+1/n)^n*n^(1/n)", "(1+1/n)^n*n^(1/n)", "n", "oo"),
        ("limit-sin(a*x)/sin(b*x)-0", "sin(a*x)/sin(b*x)", "x", "0"),
        ("limit-(x^a-1)/(x^b-1)-1", "(x^a-1)/(x^b-1)", "x", "1"),
        ("limit-(1+a*x)^(1/x)-0", "(1+a*x)^(1/x)", "x", "0"),
        ("limit-(a^x-b^x)/x-0", "(a^x-b^x)/x", "x", "0"),
    ]:
        case(id, "limit", e=f, v=v, pt=pt)

    # ---- Solve with radicals and parameters (sorted numerical roots of the first unknown at the parameters)
    for id, eqs, vs in [
        ("solve-x^2+a*x+b", ["x^2+a*x+b"], ["x"]),
        ("solve-x^4-a*x^2+b", ["x^4-a*x^2+b"], ["x"]),
        ("solve-x+y=a,x*y=b", ["x+y-a", "x*y-b"], ["x", "y"]),
        ("solve-ellipse-line-param", ["x^2+2*y^2-3*a", "x-y-b"], ["x", "y"]),
        ("solve-circles-tangent-param", ["x^2+y^2-1", "(x-a)^2+y^2-1"], ["x", "y"]),
        ("solve-symmetric-3-radicals", ["x^2+y^2+z^2-3", "x+y+z-1", "x*y*z-1"], ["x", "y", "z"]),
        ("solve-cyclic-3", ["x^2-y-1", "y^2-z-1", "z^2-x-1"], ["x", "y", "z"]),
        ("solve-cubic-param", ["x^3+a*x+b"], ["x"]),
        ("solve-linear-param-2x2", ["a*x+y-1", "x+b*y-2"], ["x", "y"]),
        ("solve-sqrt-equation", ["sqrt(x+a)-x+1"], ["x"]),
    ]:
        case(id, "solve", eqs=eqs, vars=vs)

    # ---- Series at singular points (value of the truncated series at 1/1000)
    for id, f, order in [
        ("series-1/(exp(x)-1)-8", "1/(exp(x)-1)", 8),
        ("series-log(x)*sin(x)-6", "log(x)*sin(x)", 6),
        ("series-x^x-5", "x^x", 5),
        ("series-cot(x)/x^2-8", "cot(x)/x^2", 8),
        ("series-sqrt(x)*exp(x)/(1-x)-6", "sqrt(x)*exp(x)/(1-x)", 6),
        ("series-gamma(x)-5", "Gamma(x)", 5),
        ("series-(1+x)^(1/x)-5", "(1+x)^(1/x)", 5),
        ("series-besselJ(0,x)/x^2-6", "besselJ(0,x)/x^2", 6),
        ("series-x^2*log(x)/(1-cos(x))-4", "x^2*log(x)/(1-cos(x))", 4),
    ]:
        case(id, "series", e=f, n=order)

    # ---- RSolve (value of the solution at n = 10)
    for id, rec, ics in [
        ("rsolve-fibonacci", "a(n+2)-a(n+1)-a(n)", ["a(0)", "a(1)-1"]),
        ("rsolve-a(n+1)=2a(n)+n", "a(n+1)-2*a(n)-n", ["a(0)-1"]),
        ("rsolve-resonant-2^n", "a(n+2)-3*a(n+1)+2*a(n)-2^n", ["a(0)", "a(1)-1"]),
        ("rsolve-a(n+1)=(n+1)a(n)", "a(n+1)-(n+1)*a(n)", ["a(0)-1"]),
        ("rsolve-a(n+1)=a(n)/(n+2)+1", "a(n+1)-a(n)/(n+2)-1", ["a(0)-1"]),
        ("rsolve-a(n+2)=4a(n+1)-4a(n)+n", "a(n+2)-4*a(n+1)+4*a(n)-n", ["a(0)-1", "a(1)"]),
    ]:
        case(id, "rsolve", rec=rec, ics=ics)

    # ---- exact matrices
    case("eigenvalues-3x3-int", "eigenvalues", m=[["2", "1", "0"], ["1", "3", "1"], ["0", "1", "4"]])
    case("eigenvalues-4x4-int", "eigenvalues", m=[["1", "2", "0", "1"], ["2", "1", "1", "0"], ["0", "1", "3", "2"], ["1", "0", "2", "3"]])
    case("eigenvalues-2x2-symbolic", "eigenvalues", m=[["a", "b"], ["b", "c"]])
    case("eigenvectors-3x3-int", "eigenvectors", m=[["2", "1", "0"], ["1", "3", "1"], ["0", "1", "4"]])
    case("eigenvectors-2x2-symbolic", "eigenvectors", m=[["a", "b"], ["b", "a"]])
    case("inverse-3x3-symbolic", "inverse", m=[["a", "b", "c"], ["1", "a", "b"], ["0", "1", "a"]])
    case("det-5x5-symbolic", "det", m=[[f"{(i * j) % 5 + 1} + x*{(i + j) % 3}" for j in range(5)] for i in range(5)])

    # ---- N at 30 digits and D of special functions (seeded random arguments)
    for fam, tmpl in [("besselJ", "besselJ(0, {q})"), ("besselK", "besselK(1/3, {q})"), ("gamma", "Gamma({q})"),
                      ("zeta", "zeta({q} + 1)"), ("polylog", "polyLog(2, 1/{d})"),
                      ("hyp2f1", "hypergeometric2F1(1/2, 1/3, 5/4, 1/{d})"), ("ellipticE", "ellipticE(1/{d})"),
                      ("erf", "erf({q})"), ("airyAi", "airyAi({q})"), ("zeta-complex", "zeta({q} + I)"),
                      ("polygamma", "polygamma(2, {q})"), ("hurwitz", "hurwitzZeta(2, 1/{d})"),
                      ("lambertW", "lambertW({q})"), ("logGamma", "logGamma({q})")]:
        case(f"N30-{fam}", "N", e=tmpl.format(q=rq(1, 9), d=rng.randint(3, 11)), d=30)
    for fam, f in [("besselJ", "besselJ(2, x^2)"), ("gamma", "Gamma(x^2 + 1)"), ("hurwitz", "hurwitzZeta(2, x^2)"),
                   ("polylog", "polyLog(3, x^2)"), ("hyp2f1", "hypergeometric2F1(1, 2, 3, x)"),
                   ("besselK", "besselK(1, sqrt(x))"), ("ellipticK", "ellipticK(x^2)"), ("polygamma", "polygamma(2, 2*x)")]:
        case(f"D-{fam}", "diff", e=f, v="x")

    # ---- rational functions, polynomials
    case("together-3var", "together", e="1/(x-y) + 1/(y-z) + 1/(z-x) + x/(x*y+z) - y/(x+y*z)")
    case("apart-param", "apart", e="1/((x^2-a^2)*(x^2-b^2)*(x+c))", v="x")
    case("apart-2var", "apart", e="(x^3+y)/((x-y)*(x+y)^2*(x^2+y^2))", v="x")
    case("cancel-3var", "cancel", e="(x^4-y^4)*(x+z)/((x^2-y^2)*(x^2+2*x*z+z^2))")
    case("factor-x^6-y^6", "factor", e="x^6 - y^6")
    case("factor-3var-symmetric", "factor", e="x^3*y + x^3*z + x*y^3 + y^3*z + x*z^3 + y*z^3 - 2*x^2*y^2 - 2*x^2*z^2 - 2*y^2*z^2")
    case("expand-trig-product", "expand", e="(sin(x) + cos(x))^6*(cos(y) - sin(y))^4")
    case("trigexpand-sin(5x)", "trig_expand", e="sin(5*x) + cos(3*x + 2*y)")
    case("trigreduce-sin^4cos^3", "trig_reduce", e="sin(x)^4*cos(x)^3 + sin(x)^2*cos(y)^2")
    case("polynomialreduce-2var", "polyreduce", f="x^3*y + x*y^2 + y + x^5", polys=["x*y - 1", "y^2 - x"], vars=["x", "y"])
    case("polynomialreduce-3var", "polyreduce", f="x^4 + y^4 + z^4 + x*y*z", polys=["x^2 + y - z", "y^2 + z - x", "z^2 + x - y"], vars=["x", "y", "z"])
    case("groebner-circle-hyperbola", "groebner", polys=["x^2 + y^2 - 1", "x*y - 1/2"], vars=["x", "y"])
    case("groebner-cyclic3", "groebner", polys=["x + y + z", "x*y + y*z + z*x", "x*y*z - 1"], vars=["x", "y", "z"])
    case("groebner-4var-system", "groebner", polys=["x^2 + y*z - 1", "y^2 + z*t - 2", "z^2 + t*x - 3", "t^2 + x*y - 4"], vars=["x", "y", "z", "t"])
    case("resultant-param-cubic-quadratic", "resultant", f="x^3 + a*x + b", g="x^2 + c*x + m")
    case("discriminant-param-quartic", "discriminant", f="x^4 + a*x^2 + b*x + c")
    # ---- algebraic numbers
    case("minimalpolynomial-sqrt2+sqrt3+sqrt5", "minpoly", e="sqrt(2) + sqrt(3) + sqrt(5)")
    case("minimalpolynomial-nested", "minpoly", e="sqrt(5 + 2*sqrt(6)) + 3^(1/3)")
    case("rootreduce-sum-radicals", "rootreduce", e="2^(1/3) + sqrt(3)")
    INPUT.write_text(json.dumps({"seed": 20261027, "at": AT, "cases": cases}, indent=1) + "\n")
    print(f"{len(cases)} cases -> {INPUT.name}")


# ------------------------------------------------------------------------------------------------ WolfSymb

def _frac(e):
    return Fraction(str(e).replace(" ", ""))


_CPLX = re.compile(r"^\s*(-?[\d.eE+-]+?)?\s*(?:([+-])\s*(-?[\d.eE+-]+)\*?I)?\s*$")


def _parts(s):
    """(re, im) of a printed numerical value as Decimals."""
    from decimal import Decimal
    s = str(s).strip().replace("+ -", "- ").replace("*I", "I")
    m = re.match(r"^(-?[\d.]+(?:e[+-]?\d+)?)?\s*(?:([+-])\s*([\d.]+(?:e[+-]?\d+)?)I)?$", s)
    if not m:
        raise ValueError(f"cannot read the number {s!r}")
    re_ = Decimal(m.group(1)) if m.group(1) else Decimal(0)
    im = Decimal(m.group(3)) * (-1 if m.group(2) == "-" else 1) if m.group(3) else Decimal(0)
    return re_, im


def _mpval(e):
    """(re, im) Decimals of a closed expression through mpmath: the signature of results whose heads (factorial, gamma,
    pochhammer, ...) WolfSymb cannot evaluate numerically. Only used to read a signature, never inside a timing."""
    import mpmath
    from decimal import Decimal
    with mpmath.workdps(40):
        v = mpmath.mpc(_mp(e, mpmath))
        return Decimal(mpmath.nstr(v.real, 30)), Decimal(mpmath.nstr(v.imag, 30))


def _mp(e, mp):
    k = e.kind
    if k == "number":
        s = str(e).replace(" ", "")
        if "I" in s:
            re_, im = _parts(s)
            return mp.mpc(mp.mpf(str(re_)), mp.mpf(str(im)))
        if "/" in s:
            a, b = s.split("/")
            return mp.mpf(int(a)) / int(b)
        return mp.mpf(int(s))
    if k == "constant":
        return {"pi": mp.pi, "e": mp.e, "EulerGamma": mp.euler}[str(e)]
    if k == "add":
        return sum((_mp(a, mp) for a in e.args), mp.mpf(0))
    if k == "mul":
        r = mp.mpf(1)
        for a in e.args:
            r = r * _mp(a, mp)
        return r
    if k == "pow":
        return _mp(e.args[0], mp) ** _mp(e.args[1], mp)
    if k == "call":
        if not str(e).startswith(e.name + "("):
            raise ValueError(f"mpmath fallback: derivative or modified head {e}")
        f = {"exp": mp.exp, "log": mp.log, "sin": mp.sin, "cos": mp.cos, "atan": mp.atan, "gamma": mp.gamma,
             "factorial": mp.factorial, "logGamma": mp.loggamma, "lambertW": mp.lambertw, "zeta": mp.zeta,
             "pochhammer": mp.rf, "polygamma": lambda n, z: mp.polygamma(int(n), z), "erf": mp.erf,
             "airyAi": mp.airyai}[e.name]
        return f(*[_mp(a, mp) for a in e.args])
    raise ValueError(f"mpmath fallback: {k}")


def _build(c):
    import wolfsymb as w
    from decimal import Decimal
    pa = w.parse
    S = {n: w.symbols(n)[0] for n in ("x", "y", "z", "a", "b", "c", "m", "n", "t", "k")}
    q = lambda v: w.rational(*map(int, v.split("/"))) if "/" in v else w.number(int(v))
    at = {S[n]: q(v) for n, v in AT.items()}
    op = c["op"]
    x, k = S["x"], S["k"]
    oo = w.oo

    def bound(s):
        return oo if s == "oo" else (-oo if s == "-oo" else pa(s))

    def ratq(e):
        return str(_frac(w.substitute(e, at)))

    def val(e, point=None):  # (re, im) Decimals of the numerical value at the point
        e = w.substitute(e, point if point is not None else at)
        try:
            return _parts(w.evaluate(e, backend="arb", digits=30))
        except Exception:  # heads WolfSymb cannot evaluate yet (gamma, factorial, ...): an independent mpmath value
            return _mpval(e)

    def numi(e, point=None):
        return str(int((val(e, point)[0] * 10**10).to_integral_value()))

    def r8(d):
        return int((d * 10**8).to_integral_value())

    if op in ("sum", "product"):
        e, lo, hi = pa(c["e"]), bound(c["lo"]), bound(c["hi"])
        from wolfsymb import summation
        fn = summation.closed_sum if op == "sum" else summation.closed_product
        return (lambda: fn(e, k, lo, hi)), numi
    if op == "integrate":
        e, lo, hi = pa(c["e"]), bound(c["lo"]), bound(c["hi"])
        return (lambda: w.integrate(e, x, lo, hi)), numi
    if op == "limit":
        e, v, pt = pa(c["e"]), S[c["v"]], bound(c["pt"])
        return (lambda: w.limit(e, v, pt)), numi
    if op == "solve":
        eqs, vs = [pa(s) for s in c["eqs"]], [S[n] for n in c["vars"]]
        point = {S[n]: at[S[n]] for n in AT if n not in c["vars"]}

        def sig(r):
            sols = r.exact()
            vals = []
            for s in sols:
                v = s[vs[0]]
                if hasattr(v, "at"):  # AlgebraicFunction: all its conjugates at the parameter point
                    if not vals:
                        for u in v.at(point):
                            vals.append(_algval(u))
                    continue
                if hasattr(v, "n") and not hasattr(v, "is_number"):
                    vals.append(_algval(v))
                else:
                    vals.append(val(v, point))
            return sorted([r8(a), r8(b)] for a, b in vals)

        def _algval(u):
            if hasattr(u, "n") and not hasattr(u, "is_number"):
                b = u.n(30)
                return _parts(str(b.mid()) if hasattr(b, "mid") else str(b))
            return val(u, point)
        return (lambda: w.solve(eqs, vs)), sig
    if op == "series":
        e = pa(c["e"])
        pt = {x: q(SERIES_AT)}
        return (lambda: w.series(e, x, 0, c["n"])), (lambda r: numi(r.normal(), pt))
    if op == "rsolve":
        a = w.symbols("a")[0]
        eqs = [pa(s) for s in [c["rec"]] + c["ics"]]
        n = S["n"]
        f = pa("a(n)")
        return (lambda: w.rsolve(eqs, f, n)), (lambda r: numi(r, {n: w.number(10)}))
    if op == "eigenvalues":
        m = [[pa(s) for s in row] for row in c["m"]]

        def sig(r):
            return sorted(r8(val(v)[0]) for v in r)
        return (lambda: w.eigenvalues(m)), sig
    if op == "eigenvectors":
        m = [[pa(s) for s in row] for row in c["m"]]
        import numpy as np
        subs = {s: float(_frac(v)) for s, v in ((n, AT[n]) for n in AT)}

        def sig(r):
            vecs = []
            for v in zip(*(r if not hasattr(r, "tolist") else r.tolist())):  # the vectors are the columns
                row = [complex(u) if not isinstance(u, w.Expr) else complex(float(str(val(u)[0]))) for u in v]
                nrm = sum(abs(u) ** 2 for u in row) ** 0.5
                first = next(u for u in row if abs(u) > 1e-9)
                ph = first / abs(first)
                vecs.append([int(round((u / nrm / ph).real * 10**6)) for u in row])
            return sorted(vecs)
        return (lambda: w.eigenvectors(m)), sig
    if op in ("det", "inverse"):
        m = [[pa(s) for s in row] for row in c["m"]]
        if op == "det":
            return (lambda: w.matrix_det(m)), numi
        return (lambda: w.matrix_inverse(m)), (lambda r: numi(r[0][0]))
    if op == "N":
        e = pa(c["e"])

        def sig(v):  # first 25 significant digits of the real part
            s = re.match(r"\s*-?[\d.]+", str(v)).group(0).lstrip().lstrip("-").replace(".", "").lstrip("0")
            return s[:25]
        from wolfsymb import script
        return (lambda: script._numeric_or_symbolic(e, c["d"])), sig
    if op == "diff":
        e = pa(c["e"])
        return (lambda: w.diff(e, x)), numi
    if op in ("together", "cancel", "expand", "factor", "apart"):
        e = pa(c["e"])
        fn = {"together": w.together, "cancel": w.cancel, "expand": w.expand, "factor": w.factor}.get(op)
        if op == "apart":
            return (lambda: w.apart(e, S[c["v"]])), numi
        if op == "factor":
            def sig(r):
                fs = r.args if r.kind == "mul" else [r]
                return [numi(r), sum(1 for f in fs if f.kind != "number")]
            return (lambda: fn(e)), sig
        return (lambda: fn(e)), numi
    if op in ("trig_expand", "trig_reduce"):
        e = pa(c["e"])
        return (lambda: getattr(w, op)(e)), numi
    if op == "polyreduce":
        f, polys, vs = pa(c["f"]), [pa(s) for s in c["polys"]], [S[n] for n in c["vars"]]
        return (lambda: w.polynomial_reduce(f, polys, vs)), (lambda r: numi(r[1]))
    if op == "groebner":
        polys, vs = [pa(s) for s in c["polys"]], [S[n] for n in c["vars"]]

        at2 = {S["x"]: q("2/5"), S["y"]: q("3/7"), S["z"]: q("1/6"), S["t"]: q("5/3")}

        def sig(r):  # the reduced basis is unique up to scaling: each element's value ratio between two points
            return [len(r), sorted(str(_frac(w.substitute(g, at)) / _frac(w.substitute(g, at2))) for g in r)]
        return (lambda: w.groebner_basis(polys, vs, "lex")), sig
    if op in ("resultant", "discriminant"):
        f = pa(c["f"])
        if op == "resultant":
            g = pa(c["g"])
            return (lambda: w.resultant(f, g, x)), numi
        return (lambda: w.discriminant(f, x)), numi
    if op == "minpoly":
        e = pa(c["e"])
        p2, p3 = {x: w.number(2)}, {x: w.number(3)}
        return (lambda: w.minimal_polynomial(e, x)), (lambda r: str(_frac(w.substitute(r, p2)) / _frac(w.substitute(r, p3))))
    if op == "rootreduce":
        e = pa(c["e"])
        return (lambda: w.root_reduce(e)), numi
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
        print(f"{r['id']:44s} {r.get('median_seconds', float('nan')):10.6f}  {str(r.get('signature', r.get('error')))[:70]}", flush=True)
    out = dict(schema="wolfsymb-core-wave7/1", system="WolfSymb", python=sys.version.split()[0],
               machine=platform.machine(), platform=platform.platform(), results=rows)
    (HERE / os.environ.get("WS_BENCH_OUT", "core_wave7_wolfsymb.json")).write_text(json.dumps(out, indent=1, default=str) + "\n")


def _norm(s):
    return json.dumps(s, sort_keys=True, default=str) if not isinstance(s, str) else s.replace(" ", "")


def compare():
    ws = {r["id"]: r for r in json.loads((HERE / os.environ.get("WS_BENCH_OUT", "core_wave7_wolfsymb.json")).read_text())["results"]}
    mm = {r["id"]: r for r in json.loads((HERE / "core_wave7_mathematica.json").read_text())["results"]}
    rows = []
    for id, a in ws.items():
        b = mm.get(id, {})
        ok = "error" not in a and "median_seconds" in b and not b.get("timeout")
        agree = ok and _norm(a["signature"]) == _norm(b.get("signature"))
        cached = ok and (a["median_seconds"] < a["first_seconds"] / 5 or b["median_seconds"] < b["first_seconds"] / 5)
        key = "first_seconds" if cached else "median_seconds"
        ratio = b[key] / a[key] if ok and a[key] > 0 else None
        rows.append(dict(id=id, timing=key if ok else None, wolfsymb_s=a.get(key), mathematica_s=b.get(key),
                         speedup=ratio, signatures_agree=agree, wolfsymb_error=a.get("error"),
                         mathematica_timeout=b.get("timeout", False),
                         wolfsymb_signature=a.get("signature"), mathematica_signature=b.get("signature")))
    (HERE / "core_wave7_comparison.json").write_text(json.dumps(dict(results=rows), indent=1, default=str) + "\n")
    print(f"{'case':44s} {'WolfSymb s':>11s} {'Mathematica s':>13s} {'speedup':>8s}  agree")
    for r in rows:
        f = lambda v: f"{v:11.6f}" if isinstance(v, float) else f"{'-':>11s}"
        sp = f"{r['speedup']:8.2f}" if r["speedup"] else f"{'-':>8s}"
        print(f"{r['id']:44s} {f(r['wolfsymb_s'])} {f(r['mathematica_s']):>13s} {sp}  {r['signatures_agree']} {'first' if r['timing'] == 'first_seconds' else ''}"
              + (f"  WS error: {r['wolfsymb_error']}" if r["wolfsymb_error"] else ""))
    sp = [r["speedup"] for r in rows if r["speedup"] and r["signatures_agree"]]
    if sp:
        print(f"median speedup over {len(sp)} agreeing cases: {statistics.median(sp):.2f}x; "
              f"slower than Mathematica: {sum(1 for s in sp if s < 1)}; "
              f"disagreeing or failing: {len(rows) - len(sp)}")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "run"
    {"generate": generate, "run": lambda: run(set(sys.argv[2].split(",")) if len(sys.argv) > 2 else None),
     "compare": compare}[cmd]()
