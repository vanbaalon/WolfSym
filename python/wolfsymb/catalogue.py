"""The function catalogue (GFX-CORE-004): for every typed function head, its identity, arity, domain,
branch convention and which evaluators implement it.

``function_catalogue()`` returns a JSON-compatible dict keyed by the native head name. Evaluators:

- ``exact``: L0 folding of exact arguments (``True`` when some exact values are produced);
- ``arb_real`` / ``arb_complex``: certified ball evaluation (``evaluate(..., backend="arb")``) at real or
  non-real arguments;
- ``codegen_real`` / ``codegen_complex``: ``codegen.compile`` in double / double complex;
- ``series``: the series engine, when an argument depends on the expansion variable;
- ``diff``: differentiation: ``True`` a closed form, ``"real-variable"`` a closed form only with respect to
  a real-assumed symbol (otherwise an unevaluated derivative head), ``"derivative head"`` always an
  unevaluated derivative head, ``False`` raises.

The entries are checked against the dispatch by ``tests/unit/test_catalogue.py``, which calls every
function on every backend the catalogue claims and checks that the others raise. A declared function
(``wolfsymb.function``) is a symbolic object only: no numerical value, a derivative head for ``diff``,
Taylor coefficients through derivative heads in ``series``. Browser support is not described here (the
graphics layer publishes its own table against these identities).
"""

from __future__ import annotations

import copy

__all__ = ["function_catalogue"]

_E = dict(exact=True, arb_real=True, arb_complex=True, codegen_real=True, codegen_complex=True,
          series=True, diff=True)


def _entry(mathematica, arity, kind, domain, branch="", trust="", **evaluators):
    ev = dict(_E)
    ev.update(evaluators)
    return dict(mathematica=mathematica, arity=arity, kind=kind, domain=domain, branch=branch, trust=trust,
                evaluators=ev)


_PRINCIPAL = "principal branch (cut on (-inf, 0] for log, sqrt; as Mathematica and C99)"
_ELEM = {
    "exp": _entry("Exp", 1, "elementary", "C -> C"),
    "log": _entry("Log", 1, "elementary", "C \\ {0} -> C", "principal: Im in (-pi, pi], log(-1) = I pi"),
    "sin": _entry("Sin", 1, "elementary", "C -> C"),
    "cos": _entry("Cos", 1, "elementary", "C -> C"),
    "tan": _entry("Tan", 1, "elementary", "C minus poles -> C"),
    "sinh": _entry("Sinh", 1, "elementary", "C -> C"),
    "cosh": _entry("Cosh", 1, "elementary", "C -> C"),
    "tanh": _entry("Tanh", 1, "elementary", "C minus poles -> C"),
    "asin": _entry("ArcSin", 1, "elementary", "C -> C", _PRINCIPAL),
    "acos": _entry("ArcCos", 1, "elementary", "C -> C", _PRINCIPAL),
    "atan": _entry("ArcTan", 1, "elementary", "C minus {I, -I} -> C", _PRINCIPAL),
    "asinh": _entry("ArcSinh", 1, "elementary", "C -> C", _PRINCIPAL),
    "acosh": _entry("ArcCosh", 1, "elementary", "C -> C", _PRINCIPAL),
    "atanh": _entry("ArcTanh", 1, "elementary", "C minus {1, -1} -> C", _PRINCIPAL),
    "sec": _entry("Sec", 1, "elementary", "C minus poles -> C"),
    "csc": _entry("Csc", 1, "elementary", "C minus poles -> C"),
    "cot": _entry("Cot", 1, "elementary", "C minus poles -> C"),
    "sech": _entry("Sech", 1, "elementary", "C minus poles -> C"),
    "csch": _entry("Csch", 1, "elementary", "C minus poles -> C"),
    "coth": _entry("Coth", 1, "elementary", "C minus poles -> C"),
}
_HYP = dict(codegen_real=False, codegen_complex=False, diff="derivative head")
_HYP_TRUST = ("certified by Arb (acb_hypgeom_0f1/1f1/u/2f1/pfq; 2F1 with the exact-integer-difference flags); "
              "terminating series summed exactly; the claims concern z: d/dz is a closed form, d/d(parameter) a "
              "derivative head; series in z at 0 from the coefficients, elsewhere from d/dz")
_APPELL_TRUST = ("certified: the double series with a rigorous tail bound near the origin (cpp/holonomic horn_sum), "
                 "elsewhere certified Pfaffian transport (wolfsymb.hypergeom, HG5); d/dx, d/dy closed forms, "
                 "d/d(parameter) a derivative head; exact rational arguments outside the series region")
_HYP_POLE = "; the ordinary function raises ParameterPole at a lower parameter 0, -1, -2, ... (unless the series terminates first)"
_HYPERGEOMETRIC = [
    ("hypergeometric0F1", "Hypergeometric0F1", 2, "(b, z): entire in z" + _HYP_POLE, ""),
    ("hypergeometric0F1Regularized", "Hypergeometric0F1Regularized", 2, "(b, z): entire in b and z", ""),
    ("hypergeometric1F1", "Hypergeometric1F1", 3, "(a, b, z): Kummer M, entire in z" + _HYP_POLE, ""),
    ("hypergeometric1F1Regularized", "Hypergeometric1F1Regularized", 3, "(a, b, z): entire in a, b, z", ""),
    ("hypergeometricU", "HypergeometricU", 3, "(a, b, z): Tricomi U, entire in a and b",
     "principal: cut z in (-inf, 0], as Mathematica"),
    ("hypergeometric2F1", "Hypergeometric2F1", 4, "(a, b, c, z)" + _HYP_POLE,
     "principal: cut z in (1, inf), continuous from below, as Mathematica"),
    ("hypergeometric2F1Regularized", "Hypergeometric2F1Regularized", 4, "(a, b, c, z): entire in a, b, c",
     "principal: cut z in (1, inf), as Mathematica"),
    ("hypergeometricPFQ", "HypergeometricPFQ", -1, "hypergeometricPFQ(p, q, a1..ap, b1..bq, z) (Python: "
     "hypergeometricPFQ(a_list, b_list, z)); p <= q entire in z, p = q + 1 |z| < 1 (continuation: HG3/HG4)" + _HYP_POLE,
     "p = q + 1: cut z in (1, inf); p > q + 1 only terminating (NoCertifiedMethod otherwise)"),
    ("hypergeometricPFQRegularized", "HypergeometricPFQRegularized", -1, "pFq / prod Gamma(b_j), same layout",
     "p = q + 1: cut z in (1, inf)"),
    # Appell's double hypergeometric functions: parameters first, the arguments x, y last
    ("appellF1", "AppellF1", 6, "(a, b1, b2, c, x, y): Appell F1" + _HYP_POLE.replace("ordinary function", "function"),
     "principal: radial continuation from the origin; cuts x, y in (1, inf), continuous from below, as Mathematica"),
    ("appellF2", "AppellF2", 7, "(a, b1, b2, c1, c2, x, y): Appell F2", "principal: radial continuation; on a cut the "
     "limit from below; singular locus x y (x - 1)(y - 1)(x + y - 1) = 0"),
    ("appellF3", "AppellF3", 7, "(a1, a2, b1, b2, c, x, y): Appell F3", "principal: radial continuation; on a cut the "
     "limit from below; Mathematica's AppellF3 is on other sheets outside max(|x|, |y|) < 1 (docs)"),
    ("appellF4", "AppellF4", 6, "(a, b, c1, c2, x, y): Appell F4", "principal: radial continuation; real x, y > 0 with "
     "sqrt(x) + sqrt(y) > 1 raise BranchRequired (the conic (1 - x - y)^2 = 4 x y)"),
]
_SPECIAL = {
    "Gamma": _entry("Gamma", 1, "special", "C minus non-positive integers -> C; Gamma(a, z) the upper incomplete function (2 arguments)",
                    "Gamma(a, z): principal branch, cut z in (-inf, 0], as Mathematica",
                    trust="Python name gamma (FacetIR head Gamma)", codegen_complex=False),
    "zeta": _entry("Zeta", 1, "special", "C minus {1} -> C", trust="no closed form for zeta'",
                   codegen_real=False, codegen_complex=False, diff="derivative head"),
    "polygamma": _entry("PolyGamma", 2, "special", "order: non-negative integer; argument: C minus poles",
                        trust="series in the order is unsupported", codegen_real=False, codegen_complex=False),
    "stieltjesGamma": _entry("StieltjesGamma", 1, "special", "(n) or (n,a): non-negative integer index, complex nonsingular shift",
                             arb_complex=True, codegen_real=False, codegen_complex=False, series=False,
                             diff=False),
}
_ARB = "certified by Arb (acb_hypgeom / acb_elliptic)"
_NO_C = dict(codegen_real=False, codegen_complex=False)
_SPECIAL_008 = {
    "erf": _entry("Erf", 1, "special", "C -> C (entire)", "", _ARB + "; C erf", codegen_complex=False),
    "erfc": _entry("Erfc", 1, "special", "C -> C (entire)", "", _ARB + "; C erfc", codegen_complex=False),
    "besselJ": _entry("BesselJ", 2, "special", "order nu, argument z: C x C -> C",
                      "principal: cut z in (-inf, 0] for non-integer nu (as Mathematica and Arb)",
                      _ARB + "; real C only for an integer order (jn); d/dnu is a derivative head",
                      codegen_real="integer order", codegen_complex=False),
    "besselY": _entry("BesselY", 2, "special", "C x C minus z = 0 -> C", "principal: cut z in (-inf, 0]",
                      _ARB + "; real C only for an integer order (yn); d/dnu is a derivative head",
                      codegen_real="integer order", codegen_complex=False),
    "besselI": _entry("BesselI", 2, "special", "C x C -> C", "principal: cut z in (-inf, 0] for non-integer nu",
                      _ARB + "; d/dnu is a derivative head", **_NO_C),
    "besselK": _entry("BesselK", 2, "special", "C x C minus z = 0 -> C", "principal: cut z in (-inf, 0]",
                      _ARB + "; d/dnu is a derivative head", **_NO_C),
    "airyAi": _entry("AiryAi", 1, "special", "C -> C (entire)", "", _ARB + "; derivative airyAiPrime", **_NO_C),
    "airyBi": _entry("AiryBi", 1, "special", "C -> C (entire)", "", _ARB + "; derivative airyBiPrime", **_NO_C),
    "airyAiPrime": _entry("AiryAiPrime", 1, "special", "C -> C (entire)", "", _ARB + "; Ai'' = z Ai", **_NO_C),
    "airyBiPrime": _entry("AiryBiPrime", 1, "special", "C -> C (entire)", "", _ARB + "; Bi'' = z Bi", **_NO_C),
    "parabolicCylinderD": _entry("ParabolicCylinderD", 2, "special", "C x C -> C (entire in z)", "",
                                 _ARB + " (Tricomi U for Re z > 0, Kummer M otherwise; DLMF 12.7.14, 12.4.1); "
                                 "d/dz = z/2 D_nu - D_(nu+1); d/dnu is a derivative head", **_NO_C),
    "gammaRegularized": _entry("GammaRegularized", 2, "special", "Q(a, z) = Gamma(a, z)/Gamma(a): C x C -> C (entire in a)",
                               "principal: cut z in (-inf, 0]", _ARB + "; d/da is a derivative head", **_NO_C),
    "ellipticK": _entry("EllipticK", 1, "special", "parameter m (not the modulus k = sqrt(m)): C minus {1} -> C",
                        "cut m in (1, inf); on it the value matches Mathematica (K(2) = 1.3110 - 1.3110 I)",
                        _ARB + "; K(1) is infinite (nonfinite)", **_NO_C),
    "ellipticE": _entry("EllipticE", 1, "special", "parameter m: C -> C; ellipticE(phi, m) the incomplete integral",
                        "cut m in (1, inf), as Mathematica; incomplete: where 1 - m sin^2 phi <= 0",
                        _ARB + "; shares its name with the incomplete E(phi|m) (2 arguments)", **_NO_C),
    "ellipticF": _entry("EllipticF", 2, "special", "amplitude phi, parameter m: C x C -> C",
                        "where 1 - m sin^2 phi <= 0, as Mathematica", _ARB + "; quasi-periodic: F(phi + pi) = F(phi) + 2 K",
                        **_NO_C),
    "ellipticPi": _entry("EllipticPi", 2, "special", "characteristic n, parameter m (ellipticPi(n, phi, m) incomplete)",
                         "cut m in (1, inf); n > 1 real: the Cauchy principal value, as Mathematica",
                         _ARB + "; shares its name with the incomplete Pi(n; phi|m) (3 arguments)", **_NO_C),
    "carlsonRF": _entry("CarlsonRF", 3, "special", "symmetric, homogeneous of degree -1/2",
                        "principal (Carlson's integral); values as Mathematica", _ARB, **_NO_C),
    "carlsonRD": _entry("CarlsonRD", 3, "special", "R_J(x, y, z, z), degree -3/2", "principal", _ARB, **_NO_C),
    "carlsonRJ": _entry("CarlsonRJ", 4, "special", "degree -3/2", "p < 0 <= x, y, z: the Cauchy principal value",
                        _ARB + " (rj_integration where the duplication algorithm is unsafe)", **_NO_C),
    "carlsonRC": _entry("CarlsonRC", 2, "special", "R_F(x, y, y), elementary", "y < 0 <= x: the Cauchy principal value",
                        _ARB, **_NO_C),
    "carlsonRG": _entry("CarlsonRG", 3, "special", "symmetric, degree 1/2", "principal", _ARB, **_NO_C),
    **{f"jacobi{k}": _entry(f"Jacobi{k}", 2, "special", "(u, m): meromorphic in u", "no cuts (single-valued)",
                            "Arb theta functions, tau = I K(1 - m)/K(m); d/dm closed form", **_NO_C) for k in ("SN", "CN", "DN")},
    "jacobiAmplitude": _entry("JacobiAmplitude", 2, "special", "(u, m)", "for real m < 1 continuous along real u, "
                              "else the principal arg of cn + I sn (as Mathematica on the tested points)",
                              "Arb theta functions", **_NO_C),
    **{f"weierstrass{k}": _entry(f"Weierstrass{k}", 3, "special", "(u, g2, g3), Mathematica Weierstrass" + k + "[u, {g2, g3}]",
                                 "periodic on the lattice of the invariants", "Arb (lattice by Carlson periods, checked by "
                                 "the invariants); d/dg2, d/dg3 are derivative heads", **_NO_C)
       for k in ("P", "PPrime", "Zeta", "Sigma")},
    "expIntegralEi": _entry("ExpIntegralEi", 1, "special", "C minus {0} -> C", "cut z in (-inf, 0), as Mathematica",
                            _ARB, **_NO_C),
    "expIntegralE": _entry("ExpIntegralE", 2, "special", "order n, argument z: C x C -> C",
                           "principal: cut z in (-inf, 0]", _ARB + "; d/dn is a derivative head", **_NO_C),
    "legendreP": _entry("LegendreP", 2, "special", "(n, x), (n, m, x), (n, m, type, x): C^k -> C",
                        "type 1/2: Ferrers form, cuts (-inf, -1) and (1, inf) unless n, m are integers and m even; "
                        "type 3: Hobson, cut (-inf, 1)", _ARB + "; integer n, m expand to closed forms; d/dn, d/dm are "
                        "derivative heads", **_NO_C),
    "legendreQ": _entry("LegendreQ", 2, "special", "(n, x), (n, m, x), (n, m, type, x): C^k -> C",
                        "type 1 (default): Ferrers on -1 < x < 1, Hobson elsewhere (cut (-inf, 1)); type 2 Ferrers "
                        "everywhere; type 3 Hobson", _ARB + "; d/dn, d/dm are derivative heads", **_NO_C),
    # special-function answers of integration (plan P7)
    "sinIntegral": _entry("SinIntegral", 1, "special", "C -> C (entire)", "", _ARB, **_NO_C),
    "cosIntegral": _entry("CosIntegral", 1, "special", "C minus {0} -> C", "principal: cut z in (-inf, 0], "
                          "as Mathematica", _ARB, **_NO_C),
    "sinhIntegral": _entry("SinhIntegral", 1, "special", "C -> C (entire)", "", _ARB, **_NO_C),
    "coshIntegral": _entry("CoshIntegral", 1, "special", "C minus {0} -> C", "principal: cut z in (-inf, 0], "
                           "as Mathematica", _ARB, **_NO_C),
    "logIntegral": _entry("LogIntegral", 1, "special", "C minus {1} -> C", "li(z) = Ei(log z): cut z in (-inf, 0]; "
                          "real on (0, 1) and (1, inf), as Mathematica", _ARB, **_NO_C),
    "erfi": _entry("Erfi", 1, "special", "C -> C (entire)", "", _ARB, **_NO_C),
    "fresnelS": _entry("FresnelS", 1, "special", "C -> C (entire)", "int_0^z sin(pi t^2/2) dt", _ARB, **_NO_C),
    "fresnelC": _entry("FresnelC", 1, "special", "C -> C (entire)", "int_0^z cos(pi t^2/2) dt", _ARB, **_NO_C),
    "polyLog": _entry("PolyLog", 2, "special", "order s, argument z: C x C -> C", "principal: cut z in (1, inf)",
                      _ARB + " (acb_polylog); d/ds is a derivative head", **_NO_C),
    # hypergeometric functions (HG-01, docs/hypergeom-contract.md): parameters first, the argument z last
    **{name: _entry(mma, arity, "special", domain, branch,
                    _APPELL_TRUST if name.startswith("appell") else _HYP_TRUST, **_HYP)
       for name, mma, arity, domain, branch in _HYPERGEOMETRIC},
}
_PROJ_NOTE = "not holomorphic"
_PROJ = {
    "re": _entry("Re", 1, "projection", "C -> R", trust=_PROJ_NOTE, series=False, diff="real-variable"),
    "im": _entry("Im", 1, "projection", "C -> R", trust=_PROJ_NOTE, series=False, diff="real-variable"),
    "conjugate": _entry("Conjugate", 1, "projection", "C -> C", trust=_PROJ_NOTE, series=False,
                        diff="real-variable"),
    "abs": _entry("Abs", 1, "projection", "C -> [0, inf)", trust=_PROJ_NOTE + "; Python wolfsymb.abs / modulus",
                  series=False, diff="real-variable"),
    "arg": _entry("Arg", 1, "projection", "C \\ {0} -> (-pi, pi]",
                  "principal; arg(-1) = pi (the negative real axis belongs to the upper side); arg(0) undefined "
                  "(UndefinedValueError, NAN in C); C keeps signed zeros (carg(-1 - 0i) = -pi)",
                  _PROJ_NOTE, series=False, diff="real-variable"),
    "atan2": _entry("ArcTan", 2, "projection", "R x R \\ {(0, 0)} -> (-pi, pi]",
                    "atan2(y, x), y first (Mathematica ArcTan[x, y]); atan2(0, x < 0) = pi; atan2(0, 0) undefined",
                    "real arguments only (NAN in complex C for non-real input)", arb_complex=False, series=False),
}
_PRED_NOTE = "a predicate as a value is 1 or 0; undecided raises (Arb) or is NAN (C)"
_PRED = {
    "lt": _entry("Less", 2, "predicate", "R x R -> Boolean", "gt(a, b) is stored as lt(b, a)",
                 _PRED_NOTE + "; ordering a non-real value is an error", arb_complex=False, series=False,
                 diff=False),
    "le": _entry("LessEqual", 2, "predicate", "R x R -> Boolean", "ge(a, b) is stored as le(b, a)",
                 _PRED_NOTE + "; ordering a non-real value is an error", arb_complex=False, series=False,
                 diff=False),
    "eq": _entry("Equal", 2, "predicate", "C x C -> Boolean", "symmetric (canonical argument order)",
                 _PRED_NOTE + "; truth() falls back to the exact zero test", series=False, diff=False),
    "ne": _entry("Unequal", 2, "predicate", "C x C -> Boolean", "symmetric", _PRED_NOTE, series=False, diff=False),
    "not": _entry("Not", 1, "logic", "Boolean -> Boolean", "", "Kleene logic", series=False, diff=False),
    "true": _entry("True", 0, "logic", "Boolean", "nullary, printed true", series=False, diff=False),
    "false": _entry("False", 0, "logic", "Boolean", "nullary, printed false", series=False, diff=False),
}
_STEP_NOTE = ("real arguments only (a non-real number raises; NAN in complex C for non-real input); "
              "Arb decides a value next to a jump at higher precision or raises NumericalPrecisionError")
_STEP = dict(arb_complex=False, series=False, diff="derivative head")
_SCALAR = {
    "floor": _entry("Floor", 1, "real helper", "R -> Z", "jumps at the integers", _STEP_NOTE, **_STEP),
    "ceil": _entry("Ceiling", 1, "real helper", "R -> Z", "jumps at the integers", _STEP_NOTE, **_STEP),
    "truncate": _entry("IntegerPart", 1, "real helper", "R -> Z", "towards 0; jumps at the non-zero integers",
                       _STEP_NOTE, **_STEP),
    "round": _entry("Round", 1, "real helper", "R -> Z", "ties to even (round(5/2) = 2); C rint",
                    _STEP_NOTE + "; Python wolfsymb.round", **_STEP),
    "fractionalPart": _entry("FractionalPart", 1, "real helper", "R -> (-1, 1)",
                             "x - truncate(x): the sign of x (fractionalPart(-7/2) = -1/2)", _STEP_NOTE, **_STEP),
    "sign": _entry("Sign", 1, "real helper", "R -> {-1, 0, 1}", "sign(0) = 0; not the phase of a complex number",
                   _STEP_NOTE, **_STEP),
    "unitStep": _entry("UnitStep", 1, "real helper", "R -> {0, 1}", "unitStep(0) = 1 (as Mathematica)",
                       _STEP_NOTE, **_STEP),
}
_VAR = {
    "min": _entry("Min", -1, "real helper", "R^n -> R", "flattened, numbers reduced, sorted; clamp(x, lo, hi) = "
                  "min(max(x, lo), hi) (Mathematica Clip[x, {lo, hi}])",
                  "real arguments only; C propagates NAN (unlike fmin); derivative piecewise (undefined at ties)",
                  arb_complex=False, series=False),
    "max": _entry("Max", -1, "real helper", "R^n -> R", "flattened, numbers reduced, sorted",
                  "real arguments only; C propagates NAN (unlike fmax); derivative piecewise (undefined at ties)",
                  arb_complex=False, series=False),
    "and": _entry("And", -1, "logic", "Boolean^n -> Boolean", "flattened, sorted; and() = true",
                  "Kleene logic; evaluated lazily", series=False, diff=False),
    "or": _entry("Or", -1, "logic", "Boolean^n -> Boolean", "flattened, sorted; or() = false",
                 "Kleene logic; evaluated lazily", series=False, diff=False),
    "piecewise": _entry("Piecewise", -1, "logic", "values and conditions -> value",
                        "piecewise(v1, c1, ..., default); first true condition wins",
                        "only the chosen branch is evaluated; derivative branchwise (undefined on boundaries)",
                        series=False),
    "eta": _entry("eta", -1, "variadic", "eta(u, s1, ..., sk)", "",
                  "depth >= 2: an estimated tail (certified=False)", codegen_real=False, codegen_complex=False),
    "mzv": _entry("MZV", -1, "variadic", "zeta(s1, ..., sk), integer indices", "", "", arb_complex=False,
                  codegen_real=False, codegen_complex=False, series=False, diff=False),
    "hpl": _entry("HPL", -1, "variadic", "hpl(x, m1, ..., mk)", "on the cut x > 1 the value is read at x + i0", "",
                  codegen_real=False, codegen_complex=False),
    "mpl": _entry("G", -1, "variadic", "mpl(y, a1, ..., an)", "straight path from 0 to y; a letter on it as y + i0",
                  "", codegen_real=False, codegen_complex=False, series=False),
    "ncmul": _entry("NonCommutativeMultiply", -1, "variadic", "noncommutative product", "", "symbolic only",
                    exact=True, arb_real=False, arb_complex=False, codegen_real=False, codegen_complex=False,
                    series=False),
}

_PHYSICS = {
    "harmonicNumber": _entry("HarmonicNumber", 1, "special", "(n) or (n,r): harmonic continuation; finite sums for integer n>=0",
        "principal shifted-zeta branch; r=1 evaluated without subtracting poles", "certified by Arb; order derivatives remain symbolic", **_NO_C),
    "hurwitzZeta": _entry("HurwitzZeta", 2, "special", "complex s,a; s!=1, shift off singular points",
        "principal in a; pole at s=1", "certified by Arb; d/da closed, d/ds symbolic; Laurent at s=1", **_NO_C),
    "barnesG": _entry("BarnesG", 1, "special", "C -> C (entire)", "G(1)=1; G(z+1)=Gamma(z)G(z)",
        "certified by Arb; logarithms use the separate principal log convention", **_NO_C),
    "ellipticTheta": _entry("EllipticTheta", 3, "special", "j=1..4; (j,q) or (j,z,q); abs(q)<1",
        "q=exp(i*pi*tau); classical z; principal q^(1/4)", "Arb theta jet with z/pi and Log(q)/(i*pi); z derivatives <=64", **_NO_C),
}

_CATALOGUE = {**_ELEM, **_SPECIAL, **_SPECIAL_008, **_PHYSICS, **_PROJ, **_PRED, **_SCALAR, **_VAR}


def function_catalogue() -> dict:
    """The catalogue (a fresh copy, JSON-compatible): native name -> {mathematica, arity (-1:
    variadic), kind, domain, branch, trust, evaluators}. ``"declared"`` describes functions made with
    ``wolfsymb.function``."""
    out = copy.deepcopy(_CATALOGUE)
    out["declared"] = dict(mathematica="", arity=None, kind="declared", domain="any",
                           branch="", trust="a symbolic object without a numerical implementation",
                           evaluators=dict(exact=False, arb_real=False, arb_complex=False, codegen_real=False,
                                           codegen_complex=False, series="derivative heads",
                                           diff="derivative head"))
    return out
