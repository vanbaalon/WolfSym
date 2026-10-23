"""The V1 benchmark suite so far (M1 kernel, M2 series, M3 algebras) and the
M3 gate: median speedup over Mathematica of at least 10x.

    python -m tests.benchmarks.suite wl        # writes suite.wl (times Mathematica)
    python -m tests.benchmarks.suite run       # times WolfSymb, writes suite_wolfsymb.json
    python -m tests.benchmarks.suite report    # combines with suite_mathematica.json

Evaluate suite.wl in a Wolfram kernel and save its JSON output as
suite_mathematica.json. Every task is timed as the best of three runs, with
Mathematica's caches cleared before each run (a Mathematica task over 5 s
runs once; 300 s is the time limit). The Mathematica code for
noncommutative algebras is a straightforward user-level implementation
(rewrite rules on word heads), since Mathematica has no built-in for them.
"""

from __future__ import annotations

import json
import statistics
import sys
import time
from fractions import Fraction
from pathlib import Path

import wolfsymb as ws

HERE = Path(__file__).parent
OURS = HERE / "suite_wolfsymb.json"
THEIRS = HERE / "suite_mathematica.json"

x, y, z, t, u, g, a, eps, alpha, q = ws.symbols("x y z t u g a eps alpha q")
xp, xm = ws.symbols("xp xm")
I = ws.I

# Shared Mathematica definitions for the noncommutative tasks.
MMA_PRELUDE = r"""
ClearAll[mul, mulS, powS, nmul, wW, wV, wS, wSU, wC, pw, g1, g2, fac, res, gbz, mom, p];
mul[p_, q_, w_] := Expand[Distribute[nmul[Expand[p], Expand[q]]] /. nmul[c1_. w[x___], c2_. w[y___]] :> c1 c2 w[x, y]];
(* binary powering, as WolfSymb's ** does *)
pw[p_, 1, w_] := p;
pw[p_, n_?EvenQ, w_] := With[{s = pw[p, n/2, w]}, mul[s, s, w]];
pw[p_, n_, w_] := mul[pw[p, n - 1, w], p, w];
powS[p_, 1] := p;
powS[p_, n_?EvenQ] := With[{s = powS[p, n/2]}, mulS[s, s]];
powS[p_, n_] := mulS[powS[p, n - 1], p];
wW[l___, a, ad, r___] := wW[l, ad, a, r] + wW[l, r];
wV[l___, L[m_], L[n_], r___] /; m > n := wV[l, L[n], L[m], r] + (m - n) wV[l, L[m + n], r] + c/12 (m^3 - m) KroneckerDelta[m + n] wV[l, r];
wSU[l___, f, e, r___] := wSU[l, e, f, r] - wSU[l, h, r];
wSU[l___, h, e, r___] := wSU[l, e, h, r] + 2 wSU[l, e, r];
wSU[l___, h, f, r___] := wSU[l, f, h, r] - 2 wSU[l, f, r];
mulS[p_, q_] := Expand[Distribute[nmul[Expand[p], Expand[q]]] /. nmul[c1_. wS[x___], c2_. wS[y___]] :> Together[c1 (c2 /. u -> u + I Length[{x}])] wS[x, y]];
wC[l___, g[i_], g[j_], r___] /; i > j := -wC[l, g[j], g[i], r];
wC[l___, g[i_], g[i_], r___] := If[i == 0, 1, -1] wC[l, r];
g1 = Expand[(x + y + z + 1)^10 (x - y)^5]; g2 = Expand[(x + y + z + 1)^8 (x + 2 z)^6];
fac = Expand[(x + y + z)^6 (x - y + 1)^5 (x z + 1)^3];
res = Table[p[i]^2 - p[Mod[i, 100] + 1] + Sin[p[i]] p[Mod[i + 1, 100] + 1], {i, 100}];
gbz = GroebnerBasis[{g xp^2 - (u + I/2) xp + g, g xm^2 - (u - I/2) xm + g}, {xp, xm}, CoefficientDomain -> RationalFunctions];
mom = Expand[(p1 + 2 p2 + p3 + 3 p4)^8 (p1 - p4)^4];
"""


def _nc(algebra, gens, n):
    p = gens[0]
    for gen in gens[1:]:
        p = p + gen
    return lambda: p**n


W = ws.weyl_algebra()
SU2 = ws.lie_algebra(["e", "f", "h"], {("e", "f"): "h", ("h", "e"): "2*e", ("h", "f"): "-2*f"})
VIR = ws.virasoro_algebra()
CL4 = ws.clifford_algebra([[1, 0, 0, 0], [0, -1, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]])
SH = ws.shift_algebra("u", inverse=False)


def _zhukovsky_ring():
    return ws.quotient_ring([xp, xm], [g * xp**2 - (u + I / 2) * xp + g, g * xm**2 - (u - I / 2) * xm + g])


ZH = _zhukovsky_ring()
F20 = (1 + x + y + z + t) ** 20
RAT = sum(1 / (x + k * y + k**2) for k in range(1, 51))
G1 = ws.expand((x + y + z + 1) ** 10 * (x - y) ** 5)
G2 = ws.expand((x + y + z + 1) ** 8 * (x + 2 * z) ** 6)
FAC = ws.expand((x + y + z) ** 6 * (x - y + 1) ** 5 * (x * z + 1) ** 3)
P = ws.symbols(" ".join(f"p{i}" for i in range(1, 101)))
RES = [P[i] ** 2 - P[(i + 1) % 100] + ws.sin(P[i]) * P[(i + 2) % 100] for i in range(100)]
p1_, p2_, p3_, p4_ = ws.symbols("p1 p2 p3 p4")
MOM = ws.quotient_ring([p4_, p3_, p2_, p1_], [p1_ + p2_ + p3_ + p4_])
MOMP = ws.expand((p1_ + 2 * p2_ + p3_ + 3 * p4_) ** 8 * (p1_ - p4_) ** 4)

TASKS = [
    # ---------------------------------------------------------------- polynomial expansion
    ("M1", "fateman_20", lambda: (lambda f: ws.expand(f * (f + 1)))(ws.expand(F20)),
     "f = Expand[(1 + x + y + z + t)^20]; Expand[f (f + 1)]"),
    ("M1", "gaussian_power_200", lambda: ws.expand((x + I * y + ws.rational(1, 2)) ** 200),
     "Expand[(x + I y + 1/2)^200]"),
    ("M1", "collect_product", lambda: ws.collect(ws.expand((x + y + z + 1) ** 12 * (x - y + 2) ** 6), x),
     "Collect[Expand[(x + y + z + 1)^12 (x - y + 2)^6], x]"),
    # ---------------------------------------------------------------- rational functions
    ("M1", "together_50", lambda: ws.together(RAT),
     "Together[Sum[1/(x + k y + k^2), {k, 1, 50}]]"),
    ("M1", "cancel_300", lambda: ws.cancel((x**300 - y**300) / (x - y)),
     "Cancel[(x^300 - y^300)/(x - y)]"),
    ("M1", "gcd_trivariate", lambda: ws.gcd_poly(G1, G2),
     "PolynomialGCD[g1, g2]"),
    ("M1", "factor_trivariate", lambda: ws.factor(FAC),
     "Factor[fac]"),
    # ---------------------------------------------------------------- univariate series
    ("M2", "exp_sin_1000", lambda: ws.series(ws.exp(ws.sin(x)), x, 0, 1000),
     "Series[Exp[Sin[x]], {x, 0, 1000}]"),
    ("M2", "nested_200", lambda: ws.series(ws.log(1 + ws.sin(x) + x**2) / ws.sqrt(1 + ws.tan(x)), x, 0, 200),
     "Series[Log[1 + Sin[x] + x^2]/Sqrt[1 + Tan[x]], {x, 0, 200}]"),
    ("M2", "rational_10000", lambda: ws.series(1 / (1 - x - x**2), x, 0, 10000),
     "Series[1/(1 - x - x^2), {x, 0, 10000}]"),
    ("M2", "cancel_30", lambda: ws.series((ws.sin(ws.tan(x)) - ws.tan(ws.sin(x))) / x**7, x, 0, 30),
     "Series[(Sin[Tan[x]] - Tan[Sin[x]])/x^7, {x, 0, 30}]"),
    # ---------------------------------------------------------------- asymptotic series
    ("M2", "alpha_power_40", lambda: ws.series((1 + I / (2 * u)) ** alpha, u, ws.oo, 40),
     "Series[(1 + I/(2 u))^alpha, {u, Infinity, 40}]"),
    ("M2", "zhukovsky_explicit_40", lambda: ws.series((u + ws.sqrt(u**2 - 4 * g**2)) / (2 * g), u, ws.oo, 40),
     "Series[(u + Sqrt[u^2 - 4 g^2])/(2 g), {u, Infinity, 40}]"),
    ("M3", "zhukovsky_branch_40", lambda: ws.quotient_ring([xp], [g * xp**2 - (u + I / 2) * xp + g]).branch(xp, u, leading=u / g, order=40),
     "Series[((u + I/2) + Sqrt[(u + I/2)^2 - 4 g^2])/(2 g), {u, Infinity, 40}]"),
    # ---------------------------------------------------------------- multivariate and epsilon series
    ("M2", "gamma_eps_8", lambda: ws.series(ws.gamma(1 + eps) * ws.gamma(1 - eps) ** 2 / ws.gamma(1 - 2 * eps), eps, 0, 8),
     "Series[Gamma[1 + eps] Gamma[1 - eps]^2/Gamma[1 - 2 eps], {eps, 0, 8}]"),
    ("M3", "weighted_g_u_16", lambda: ws.series_weighted(1 / (u - g**2 - g / u), {g: Fraction(1, 2), u: 1}, 16, points={u: ws.oo}),
     "Normal[Series[1/(u - g^2 - g/u) /. {g -> g t^(1/2), u -> u/t}, {t, 0, 16}]] /. t -> 1"),
    # ---------------------------------------------------------------- derivatives
    ("M2", "jacobian_100", lambda: ws.jacobian(RES, P),
     "D[res, {Array[p, 100]}]"),
    ("M2", "diff_10_nested", lambda: ws.diff(ws.exp(ws.sin(x)) / (1 + x**2), x, 10),
     "D[Exp[Sin[x]]/(1 + x^2), {x, 10}]"),
    # ---------------------------------------------------------------- limits
    ("M2", "limit_tan_sin", lambda: ws.limit((ws.sin(ws.tan(x)) - ws.tan(ws.sin(x))) / x**7, x, 0),
     "Limit[(Sin[Tan[x]] - Tan[Sin[x]])/x^7, x -> 0]"),
    ("M2", "limit_infinity", lambda: ws.limit(x * ((1 + 1 / x) ** x - ws.E), x, ws.oo),
     "Limit[x ((1 + 1/x)^x - E), x -> Infinity]"),
    # ---------------------------------------------------------------- commutative quotients
    ("M3", "zhukovsky_reduce_20", lambda: ZH.reduce((xp + xm) ** 20),
     "Last[PolynomialReduce[(xp + xm)^20, gbz, {xp, xm}, CoefficientDomain -> RationalFunctions]]"),
    ("M3", "zhukovsky_basis", lambda: _zhukovsky_ring().basis,
     "GroebnerBasis[{g xp^2 - (u + I/2) xp + g, g xm^2 - (u - I/2) xm + g}, {xp, xm}, CoefficientDomain -> RationalFunctions]"),
    ("M3", "momentum_reduce", lambda: MOM.reduce(MOMP),
     "Last[PolynomialReduce[mom, {p1 + p2 + p3 + p4}, {p4, p3, p2, p1}]]"),
    ("M3", "groebner_cyclic4", lambda: ws.quotient_ring(
        [x, y, z, t], [x + y + z + t, x * y + y * z + z * t + t * x, x * y * z + y * z * t + z * t * x + t * x * y,
                       x * y * z * t - 1], order="degrevlex").basis,
     "GroebnerBasis[{x + y + z + t, x y + y z + z t + t x, x y z + y z t + z t x + t x y, x y z t - 1}, {x, y, z, t}, MonomialOrder -> DegreeReverseLexicographic]"),
    ("M3", "minimal_polynomial_8", lambda: ws.quotient_ring([x, y, z], [x**2 - 2, y**2 - 3, z**2 - 5]).minimal_polynomial(x + y + z, t),
     "MinimalPolynomial[Sqrt[2] + Sqrt[3] + Sqrt[5], t]"),
    # ---------------------------------------------------------------- noncommutative algebras
    ("M3", "weyl_power_30", _nc(W, W.gens, 30),
     "pw[wW[a] + wW[ad], 30, wW]"),
    ("M3", "su2_pbw_6", _nc(SU2, SU2.gens, 6),
     "pw[wSU[e] + wSU[f] + wSU[h], 6, wSU]"),
    ("M3", "virasoro_products_6", _nc(VIR, [VIR.L(m) for m in (-2, -1, 1, 2)], 6),
     "pw[wV[L[-2]] + wV[L[-1]] + wV[L[1]] + wV[L[2]], 6, wV]"),
    ("M3", "clifford_4d_10", _nc(CL4, CL4.gens, 10),
     "pw[wC[g[0]] + wC[g[1]] + wC[g[2]] + wC[g[3]], 10, wC]"),
    ("M3", "shift_power_12", _nc(SH, [SH.S, SH(u)], 12),
     "powS[wS[S] + u wS[], 12]"),
]


def run(repeats=3):
    rows = {}
    for cat, name, fn, _ in TASKS:
        fn()  # warm up (and build any lazy state outside the timing)
        times = []
        for _ in range(repeats):
            t0 = time.perf_counter()
            fn()
            times.append(time.perf_counter() - t0)
        rows[name] = min(times)
        print(f"{name:24s} {min(times) * 1e3:10.3f} ms", flush=True)
    OURS.write_text(json.dumps(rows, indent=1))
    return rows


def wolfram_program() -> str:
    items = []
    for cat, name, _, code in TASKS:
        # Best of three, except that a task over 5 s runs once; 300 s is the cap.
        items.append(f'"{name}" -> Module[{{tm = Function[ClearSystemCache[]; First[AbsoluteTiming[TimeConstrained[{code};, 300, $Failed]]]], t1}}, '
                     f't1 = tm[]; If[t1 > 5, t1, Min[t1, tm[], tm[]]]]')
    return MMA_PRELUDE + "\nExportString[<|" + ",\n".join(items) + "|>, \"JSON\"]"


def report():
    ours = json.loads(OURS.read_text())
    theirs = json.loads(THEIRS.read_text())
    lines = ["| Milestone | Task | WolfSymb | Mathematica 15 | Speedup |", "|---|---|---:|---:|---:|"]
    ratios = []
    for cat, name, _, _ in TASKS:
        o, m = ours.get(name), theirs.get(name)
        if o is None or m is None:
            continue
        r = m / o
        ratios.append(r)
        capped = m >= 299
        ms = "> 300 s (time limit)" if capped else (f"{m:.2f} s" if m >= 1 else f"{m * 1e3:.3f} ms")
        lines.append(f"| {cat} | {name} | {o * 1e3:.3f} ms | {ms} | {'> ' if capped else ''}{r:.1f}x |")
    med = statistics.median(ratios)
    lines.append("")
    lines.append(f"Median speedup over {len(ratios)} tasks: **{med:.1f}x** "
                 f"(gate: >= 10x; {'passed' if med >= 10 else 'not passed'}).")
    return "\n".join(lines), med


def main(argv):
    if argv[1:] == ["wl"]:
        (HERE / "suite.wl").write_text(wolfram_program())
        print("wrote suite.wl")
        return 0
    if argv[1:] == ["run"]:
        run()
        return 0
    if argv[1:] == ["report"]:
        text, med = report()
        print(text)
        return 0
    print(__doc__)
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
