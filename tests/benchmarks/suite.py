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
ClearAll[mul, mulS, powS, nmul, wW, wV, wS, wSU, wC, wM, pw, sparseA, sparseB, paramA, paramB, cfun, wvars, fgrad, gaussPoly, g1, g2, fac, res, gbz, mom, p];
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
sparseCols[i_] := {i, Mod[i*7 + 1, 2000], Mod[i*13 + 5, 2000], Mod[i*29 + 11, 2000], Mod[i*31 + 17, 2000]};
sparseA = SparseArray[Normal[Merge[Flatten[Table[With[{v = Mod[i + 3 k, 9] - 4}, {i + 1, sparseCols[i][[k + 1]] + 1} -> If[v == 0, 1, v]], {i, 0, 1999}, {k, 0, 4}]], Total]], {2000, 2000}];
sparseB = Table[Mod[i, 5] - 2, {i, 0, 1999}];
paramA = Normal[SparseArray[Flatten[Table[{i + 1, c + 1} -> (Mod[i + 2 c, 5] - 2) + Mod[i c, 3] g, {i, 0, 29}, {c, Union[{i, Mod[i + 1, 30], Mod[3 i + 2, 30], Mod[7 i + 5, 30]}]}]], {30, 30}]];
paramB = Table[1 + Mod[i, 2] g, {i, 0, 29}];
cfun = Compile[{{x, _Real}, {y, _Real}, {z, _Real}}, Sin[x y] + Exp[-z] x^3/(1 + y^2), RuntimeAttributes -> {Listable}, Parallelization -> True];
SeedRandom[0]; pts1 = RandomReal[1, 10^6]; pts2 = RandomReal[1, 10^6]; pts3 = RandomReal[1, 10^6]; cfun[pts1, pts2, pts3];
wvars = Table[Symbol["w" <> ToString[i]], {i, 0, 199}];
fgrad = Sum[Sin[wvars[[i + 1]] wvars[[Mod[i + 1, 200] + 1]]] wvars[[Mod[i + 7, 200] + 1]]^2, {i, 0, 199}];
gaussPoly = Expand[(x + I y + 1)^3 (x - I y)^2 (x^2 + y + I)];
wM[l___, a[i_], ad[j_], r___] := wM[l, ad[j], a[i], r] + KroneckerDelta[i, j] wM[l, r];
wM[l___, a[i_], a[j_], r___] /; i > j := wM[l, a[j], a[i], r];
wM[l___, ad[i_], ad[j_], r___] /; i > j := wM[l, ad[j], ad[i], r];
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

# ---------------------------------------------------------------- M4 data (same formulas in Mathematica)
NL = 300
UL = ws.symbols(" ".join(f"l{i}" for i in range(NL)))
DENSE = [ws.add([((i * 37 + j * 91 + i * j * 13) % 19 - 9 + (50 if i == j else 0)) * UL[j] for j in range(NL)]
                + [-(((i * 7) % 11) - 5)]) for i in range(NL)]
NS = 2000
US = ws.symbols(" ".join(f"s{i}" for i in range(NS)))


def _sparse_row(i):
    cols = [i, (i * 7 + 1) % NS, (i * 13 + 5) % NS, (i * 29 + 11) % NS, (i * 31 + 17) % NS]
    acc = {}
    for k, c in enumerate(cols):
        v = (i + 3 * k) % 9 - 4 or 1
        acc[c] = acc.get(c, 0) + v
    return ws.add([v * US[c] for c, v in acc.items() if v] + [-(i % 5 - 2)])


SPARSE = [_sparse_row(i) for i in range(NS)]
NP_ = 30
UP = ws.symbols(" ".join(f"m{i}" for i in range(NP_)))
PARAM = [ws.add([(((i + 2 * c) % 5 - 2) + ((i * c) % 3) * g) * UP[c] for c in sorted({i, (i + 1) % NP_, (i * 3 + 2) % NP_, (i * 7 + 5) % NP_})]
                + [-(1 + (i % 2) * g)]) for i in range(NP_)]
XG = ws.symbols(" ".join(f"w{i}" for i in range(200)))
FGRAD = ws.add([ws.sin(XG[i] * XG[(i + 1) % 200]) * XG[(i + 7) % 200] ** 2 for i in range(200)])
GAUSS = ws.expand((x + I * y + 1) ** 3 * (x - I * y) ** 2 * (x**2 + y + I))
WM = ws.weyl_algebra(modes=True)


def _weyl_modes():
    p = WM.zero()
    for i in range(3):
        p = p + WM.a(i) + WM.ad(i)
    return lambda: p**10


def _compiled():
    import numpy as np
    from wolfsymb.codegen import compile as wcompile
    f = wcompile([ws.sin(x * y) + ws.exp(-z) * x**3 / (1 + y**2)], [x, y, z])
    pts = np.random.default_rng(0).random((1_000_000, 3))
    f(pts[:10])
    return lambda: f(pts)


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
    # ---------------------------------------------------------------- M4 linear systems and numerics
    ("M4", "linear_dense_300", lambda: ws.solve_linear(DENSE, UL),
     "LinearSolve[Table[Mod[i*37 + j*91 + i*j*13, 19] - 9 + If[i == j, 50, 0], {i, 0, 299}, {j, 0, 299}], Table[Mod[i*7, 11] - 5, {i, 0, 299}]]"),
    ("M4", "linear_sparse_2000", lambda: ws.solve_linear(SPARSE, US),
     "LinearSolve[sparseA, sparseB]"),
    ("M4", "linear_param_30", lambda: ws.solve_linear(PARAM, UP),
     "Together[LinearSolve[paramA, paramB]]"),
    ("M4", "compiled_eval_1e6", _compiled(),
     "cfun[pts1, pts2, pts3]"),
    ("M2", "gradient_reverse_200", lambda: ws.gradient(FGRAD, XG),
     "D[fgrad, {wvars}]"),
    # ---------------------------------------------------------------- new kernel functions
    ("M1", "gaussian_factor", lambda: ws.factor(GAUSS),
     "Factor[gaussPoly]"),
    ("M1", "factor_mod_101", lambda: ws.factor(x**60 - 1, modulus=101),
     "Factor[x^60 - 1, Modulus -> 101]"),
    ("M2", "inverse_series_200", lambda: ws.inverse_series(ws.series(x * ws.exp(x), x, 0, 200)),
     "InverseSeries[Series[x Exp[x], {x, 0, 200}]]"),
    ("M2", "stirling_ratio_20", lambda: ws.series(ws.gamma(u + ws.rational(1, 2)) / ws.gamma(u), u, ws.oo, 20),
     # Mathematica returns one term beyond the order here (u^(-41/2)); O[...] truncates to exponent <= 20 in 1/u
     "Series[Gamma[u + 1/2]/Gamma[u], {u, Infinity, 20}] + O[u, Infinity]^(41/2)"),
    ("M3", "weyl_modes_3x10", _weyl_modes(),
     "pw[Sum[wM[a[i]] + wM[ad[i]], {i, 0, 2}], 10, wM]"),
]


# ---------------------------------------------------------------- SymPy and SymEngine (subprocess, time limit)

PY_PRELUDE = {
    "sympy": "import sympy as S\nfrom sympy import *\nx, y, z, t, u, g, a, eps, alpha, q = symbols('x y z t u g a eps alpha q')\nxp, xm = symbols('xp xm')\n",
    "symengine": "import symengine as S\nfrom symengine import *\nx, y, z, t, u, g, a, eps, alpha, q = symbols('x y z t u g a eps alpha q')\n",
}

# (setup, timed statement) per task; tasks without an equivalent are absent.
SYMPY = {
    "fateman_20": ("", "f = expand((1 + x + y + z + t)**20); expand(f*(f + 1))"),
    "gaussian_power_200": ("", "expand((x + I*y + Rational(1, 2))**200)"),
    "collect_product": ("", "collect(expand((x + y + z + 1)**12 * (x - y + 2)**6), x)"),
    "together_50": ("e = sum(1/(x + k*y + k**2) for k in range(1, 51))", "together(e)"),
    "cancel_300": ("", "cancel((x**300 - y**300)/(x - y))"),
    "gcd_trivariate": ("g1 = expand((x + y + z + 1)**10*(x - y)**5); g2 = expand((x + y + z + 1)**8*(x + 2*z)**6)", "gcd(g1, g2)"),
    "factor_trivariate": ("fac = expand((x + y + z)**6*(x - y + 1)**5*(x*z + 1)**3)", "factor(fac)"),
    "exp_sin_1000": ("", "series(exp(sin(x)), x, 0, 1001)"),
    "nested_200": ("", "series(log(1 + sin(x) + x**2)/sqrt(1 + tan(x)), x, 0, 201)"),
    "rational_10000": ("", "series(1/(1 - x - x**2), x, 0, 10001)"),
    "cancel_30": ("", "series((sin(tan(x)) - tan(sin(x)))/x**7, x, 0, 31)"),
    "alpha_power_40": ("", "series((1 + I/(2*u))**alpha, u, oo, 41)"),
    "zhukovsky_explicit_40": ("", "series((u + sqrt(u**2 - 4*g**2))/(2*g), u, oo, 41)"),
    "gamma_eps_8": ("", "series(gamma(1 + eps)*gamma(1 - eps)**2/gamma(1 - 2*eps), eps, 0, 9)"),
    "jacobian_100": ("P = symbols('p0:100'); res = Matrix([P[i]**2 - P[(i+1) % 100] + sin(P[i])*P[(i+2) % 100] for i in range(100)])",
                     "res.jacobian(P)"),
    "diff_10_nested": ("", "diff(exp(sin(x))/(1 + x**2), x, 10)"),
    "limit_tan_sin": ("", "limit((sin(tan(x)) - tan(sin(x)))/x**7, x, 0)"),
    "limit_infinity": ("", "limit(x*((1 + 1/x)**x - E), x, oo)"),
    "groebner_cyclic4": ("", "groebner([x + y + z + t, x*y + y*z + z*t + t*x, x*y*z + y*z*t + z*t*x + t*x*y, x*y*z*t - 1], x, y, z, t, order='grevlex')"),
    "minimal_polynomial_8": ("", "minimal_polynomial(sqrt(2) + sqrt(3) + sqrt(5), t)"),
    "momentum_reduce": ("p1, p2, p3, p4 = symbols('p1 p2 p3 p4'); mom = expand((p1 + 2*p2 + p3 + 3*p4)**8*(p1 - p4)**4)",
                        "reduced(mom, [p1 + p2 + p3 + p4], p4, p3, p2, p1)"),
    "linear_dense_300": ("A = Matrix(300, 300, lambda i, j: (i*37 + j*91 + i*j*13) % 19 - 9 + (50 if i == j else 0)); b = Matrix(300, 1, lambda i, j: (i*7) % 11 - 5)",
                         "A.LUsolve(b)"),
    "gradient_reverse_200": ("W = symbols('w0:200'); fg = sum(sin(W[i]*W[(i+1) % 200])*W[(i+7) % 200]**2 for i in range(200))",
                             "[diff(fg, v) for v in W]"),
    "gaussian_factor": ("gp = expand((x + I*y + 1)**3*(x - I*y)**2*(x**2 + y + I))", "factor(gp, extension=I)"),
    "factor_mod_101": ("", "factor(x**60 - 1, modulus=101)"),
}

SYMENGINE = {
    "fateman_20": ("", "f = expand((1 + x + y + z + t)**20); expand(f*(f + 1))"),
    "gaussian_power_200": ("", "expand((x + I*y + Rational(1, 2))**200)"),
    "exp_sin_1000": ("", "series(exp(sin(x)), x, 0, 1001)"),
    "nested_200": ("", "series(log(1 + sin(x) + x**2)/sqrt(1 + tan(x)), x, 0, 201)"),
    "rational_10000": ("", "series(1/(1 - x - x**2), x, 0, 10001)"),
    "cancel_30": ("", "series((sin(tan(x)) - tan(sin(x)))/x**7, x, 0, 31)"),
    "jacobian_100": ("P = symbols(' '.join('p%d' % i for i in range(100))); res = Matrix([P[i]**2 - P[(i+1) % 100] + sin(P[i])*P[(i+2) % 100] for i in range(100)])",
                     "res.jacobian(Matrix(P))"),
    "diff_10_nested": ("", "diff(exp(sin(x))/(1 + x**2), x, 10)"),
    "gradient_reverse_200": ("W = symbols(' '.join('w%d' % i for i in range(200))); fg = sum(sin(W[i]*W[(i+1) % 200])*W[(i+7) % 200]**2 for i in range(200))",
                             "[diff(fg, v) for v in W]"),
}

OTHER = {"sympy": HERE / "suite_sympy.json", "symengine": HERE / "suite_symengine.json"}


def run_python_system(system, limit=60.0, only=None):
    import subprocess
    table = SYMPY if system == "sympy" else SYMENGINE
    out = {}
    previous = json.loads(OTHER[system].read_text()) if only is not None and OTHER[system].exists() else {}
    for name, (setup, stmt) in table.items():
        if only is not None and name not in only:
            out[name] = previous.get(name)
            continue
        # SymPy memoises results (expand, ...): clear its cache before each run,
        # as the Mathematica side calls ClearSystemCache[].
        clear = "clear_cache()" if system == "sympy" else "pass"
        prelude = "from sympy.core.cache import clear_cache\n" if system == "sympy" else ""
        script = (PY_PRELUDE[system] + setup + "\nimport time\n" + prelude + "best = None\n"
                  "for _ in range(3):\n    " + clear + "\n    t0 = time.perf_counter()\n    " + stmt + "\n    dt = time.perf_counter() - t0\n"
                  "    best = dt if best is None else min(best, dt)\n    if dt > 5: break\nprint(best)\n")
        try:
            r = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, timeout=limit * 3 + 30)
            out[name] = float(r.stdout.strip().splitlines()[-1]) if r.returncode == 0 and r.stdout.strip() else None
            if r.returncode != 0:
                out[name] = "error"
        except subprocess.TimeoutExpired:
            out[name] = f">{limit:.0f}"
        print(f"{system:9s} {name:24s} {out[name]}", flush=True)
    OTHER[system].write_text(json.dumps(out, indent=1))
    return out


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
    others = {k: json.loads(v.read_text()) if v.exists() else {} for k, v in OTHER.items()}

    def fmt(v):
        if v is None:
            return "–"
        if isinstance(v, str):
            return "> 60 s" if v.startswith(">") else v
        return f"{v:.2f} s" if v >= 1 else f"{v * 1e3:.3f} ms"

    lines = ["| Milestone | Task | WolfSymb | Mathematica 15 | Speedup | SymPy | SymEngine |",
             "|---|---|---:|---:|---:|---:|---:|"]
    ratios = []
    for cat, name, _, _ in TASKS:
        o, m = ours.get(name), theirs.get(name)
        if o is None or m is None:
            continue
        r = m / o
        ratios.append(r)
        capped = m >= 299
        ms = "> 300 s (time limit)" if capped else fmt(m)
        lines.append(f"| {cat} | {name} | {fmt(o)} | {ms} | {'> ' if capped else ''}{r:.1f}x | "
                     f"{fmt(others['sympy'].get(name))} | {fmt(others['symengine'].get(name))} |")
    med = statistics.median(ratios)
    lines.append("")
    lines.append(f"Median speedup over Mathematica, {len(ratios)} tasks: **{med:.1f}x** "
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
    if argv[1:2] == ["python"]:
        # python [system ...] [--only task,task]: re-time some tasks, keep the rest
        args, only = argv[2:], None
        if "--only" in args:
            i = args.index("--only")
            only, args = set(args[i + 1].split(",")), args[:i] + args[i + 2:]
        for system in args or ["sympy", "symengine"]:
            run_python_system(system, only=only)
        return 0
    if argv[1:] == ["report"]:
        text, med = report()
        print(text)
        return 0
    print(__doc__)
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
