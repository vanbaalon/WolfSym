"""Special-function families: erf/erfc, Bessel J/Y/I/K, Airy, complete elliptic K/E, Ei and E_n (GFX-CORE-008).

Reference values: Mathematica 14, N[..., 25]."""

from decimal import Decimal

import numpy as np
import pytest

import wolfsymb as w
from wolfsymb import codegen


def has_derivative_head(e) -> bool:
    """True when an unevaluated derivative head (f', fderiv(...)) occurs in e (structurally, not by
    printed text)."""
    stack = [e]
    while stack:
        n = stack.pop()
        if n.kind == "call" and n.head.orders:
            return True
        stack.extend(n.args)
    return False


r, I, pi = w.rational, w.I, w.pi
z, t, m, nu = w.symbols("z t m nu")
x = w.symbol("x", real=True)

FIXTURES = [  # (expression, Mathematica real part, imaginary part)
    (w.erf(r(1, 2)), "0.52049987781304653768274665389239208151", "0"),
    (w.erfc(3), "0.0000220904969985854413727761295823203802575605895719566256", "0"),
    (w.erf(1 + I), "1.31615128169794764488027108022801147074", "0.19045346923783468628410886198671887487"),
    (w.besselJ(0, 1), "0.76519768655796655144971752610217359874", "0"),
    (w.besselY(1, 2), "-0.10703243154093754688837077203594107174", "0"),
    (w.besselI(r(1, 2), 1), "0.93767488824548764671726288439130303024", "0"),
    (w.besselK(0, 1), "0.42102443824070833333562737921226889966", "0"),
    (w.besselK(1, r(1, 10)), "9.85384478087060613484854659667881715163", "0"),
    (w.besselJ(r(1, 3), 2 + I), "0.54647993832446417535124369865176349532", "-0.52782185984857086388502594821844301529"),
    (w.airyAi(1), "0.13529241631288141552414742351546630617", "0"),
    (w.airyBi(-1), "0.10399738949694461188868999097859914464", "0"),
    (w.airyAiPrime(r(1, 2)), "-0.22491053266468389313599699032858321483", "0"),
    (w.airyBiPrime(-2), "0.27879516692116952268509756941113212896", "0"),
    (w.ellipticK(r(1, 2)), "1.85407467730137191843385034719526004622", "0"),
    (w.ellipticE(r(1, 2)), "1.35064388104767550252017473533872584135", "0"),
    (w.expIntegralEi(1), "1.89511781635593675546652093433163426863", "0"),
    (w.expIntegralE(2, 1), "0.14849550677592204791835999470133921831", "0"),
]

ON_CUTS = [  # values on the principal cuts: the side agrees with Mathematica
    (w.besselJ(r(1, 3), -2), "0.22146990907428810612521120886948838775", "0.38359713486432653963662436437732125711"),
    (w.besselI(r(1, 3), -2), "1.07939129068643151197509900844832483947", "1.86956055671624648036949465917597216975"),
    (w.besselY(0, -1), "0.08825696421567695798292676602373121983", "1.53039537311593310289943505220434719748"),
    (w.besselK(0, -1), "0.42102443824070833333562737921226889966", "-3.97746326050642263725660983266315554864"),
    (w.ellipticK(2), "1.31102877714605990523241979494555970683", "-1.31102877714605990523241979494555970685"),
    (w.ellipticE(2), "0.59907011736779610371996124614016193912", "0.59907011736779610371996124614016193912"),
    (w.expIntegralEi(-1), "-0.21938393439552027367716377546012164937", "0"),
    (w.expIntegralE(r(1, 2), -1), "-2.9253034918143632176080971737105177413", "-1.7724538509055160272981674833411451828"),
]


def close(e, re_ref, im_ref, digits=20):
    b = w.evaluate(e, backend="arb", digits=25)
    tol = Decimal(10) ** -digits
    re, im = Decimal(b.real), Decimal(b.imag) if b.imag else Decimal(0)
    return abs(re - Decimal(re_ref)) <= tol * max(1, abs(Decimal(re_ref))) and abs(im - Decimal(im_ref)) <= tol * max(1, abs(Decimal(im_ref)))


@pytest.mark.parametrize("e,re_ref,im_ref", FIXTURES + ON_CUTS, ids=lambda v: str(v) if isinstance(v, w.Expr) else "")
def test_values_agree_with_mathematica(e, re_ref, im_ref):
    assert close(e, re_ref, im_ref)


def test_exact_values_and_identity():
    assert (w.erf(0), w.erfc(0), w.ellipticK(0), w.ellipticE(0), w.ellipticE(1)) == (0, 1, pi / 2, pi / 2, 1)
    assert (w.besselJ(0, 0), w.besselJ(3, 0), w.besselI(0, 0), w.besselI(-2, 0)) == (1, 0, 1, 0)
    assert w.besselJ(nu, z) != w.besselY(nu, z) and w.besselJ(nu, z) != w.besselJ(z, nu)


def test_singular_points_have_statuses_not_values():
    res = w.evaluate_batch([w.besselY(0, z), w.besselK(1, z), w.ellipticK(z), w.expIntegralEi(z), w.erf(z)],
                           [z], [[0], [1], [r(1, 2)]], digits=20)
    assert [res.status_name(0, j) for j in range(5)] == ["nonfinite", "nonfinite", "finite", "nonfinite", "finite"]
    assert res.status_name(1, 2) == "nonfinite"                               # K(1) = inf
    assert all(res.status_name(2, j) == "finite" for j in range(5))


def test_derivatives_series_and_identities():
    assert w.diff(w.erf(z), z) == 2 * w.exp(-z ** 2) / w.sqrt(pi)
    assert w.expand(w.diff(w.besselJ(nu, z), z) - (w.besselJ(nu - 1, z) - w.besselJ(nu + 1, z)) / 2) == 0
    assert w.expand(w.diff(w.besselK(nu, z), z) + (w.besselK(nu - 1, z) + w.besselK(nu + 1, z)) / 2) == 0
    assert w.diff(w.airyAi(z), z, 2) == z * w.airyAi(z)                        # Airy's equation
    assert w.diff(w.expIntegralE(3, z), z) == -w.expIntegralE(2, z)
    assert w.diff(w.expIntegralEi(z), z) == w.exp(z) / z
    # numerical check of the elliptic derivatives at m = 1/3
    for f in (w.ellipticK, w.ellipticE):
        h, m0 = r(1, 10 ** 12), r(1, 3)
        fd = (f(m0 + h) - f(m0 - h)) / (2 * h)
        d = w.substitute(w.diff(f(m), m), {m: m0})
        assert abs(float(w.evaluate(d - fd, backend="arb", digits=40).real)) < 1e-15
    s = w.series(w.erf(t), t, 0, 6)
    assert str(s) == "2 * t / sqrt(pi) - 2 * t^3 / (3 * sqrt(pi)) + t^5 / (5 * sqrt(pi)) + O(t^7)"
    assert str(w.series(w.besselJ(0, t), t, 0, 5)) == "1 - t^2 / 4 + t^4 / 64 + O(t^6)"
    s = w.series(w.airyAi(1 + t), t, 0, 3)
    assert not any(has_derivative_head(s.coefficient(k)) for k in range(4))


def test_round_trips_and_names():
    e = (w.erf(z) + w.erfc(z) + w.besselJ(nu, z) + w.besselY(nu, z) + w.besselI(nu, z) + w.besselK(nu, z) +
         w.airyAi(z) + w.airyBi(z) + w.airyAiPrime(z) + w.airyBiPrime(z) + w.ellipticK(m) + w.ellipticE(m) +
         w.expIntegralEi(z) + w.expIntegralE(2, z))
    assert w.deserialize(w.serialize(e)) == e and w.digest(w.deserialize(w.serialize(e))) == w.digest(e)
    assert w.parse(w.to_text(e)) == e and w.from_mathematica(w.to_mathematica(e)) == e
    mma = w.to_mathematica(e)
    for name in ["Erf[z]", "BesselJ[", "AiryAiPrime[z]", "EllipticK[m]", "ExpIntegralE[2, z]"]:
        assert name in mma
    latex = w.latex(e)
    assert r"\operatorname{erf}" in latex and "J_{" in latex and r"\operatorname{Ai}'" in latex and "K\\left(m" in latex


def test_generated_code_where_c_has_the_function():
    f = codegen.compile([w.erf(x), w.erfc(x), w.besselJ(2, x), w.besselY(0, x)], [x])
    got = f(np.array([[1.5]]))[0]
    for g, e in zip(got, [w.erf(r(3, 2)), w.erfc(r(3, 2)), w.besselJ(2, r(3, 2)), w.besselY(0, r(3, 2))]):
        assert abs(g - float(w.evaluate(e, backend="arb").real)) < 1e-14
    for e in (w.airyAi(x), w.ellipticK(x), w.besselJ(r(1, 3), x), w.besselI(0, x)):
        with pytest.raises(w.errors.UnsupportedDomainError):
            codegen.compile([e], [x])


def test_scripts_and_converted_notebooks():
    import io
    from wolfsymb.convert import convert_text
    from wolfsymb.script import run_text
    ws = convert_text("a = BesselJ[0, 0] + Erf[0]\nb = D[AiryAi[x], {x, 2}]\nc = EllipticK[0]\n")
    out = io.StringIO()
    it = run_text(ws + "check(a = 1)\ncheck(b = x * airyAi(x))\ncheck(c = pi/2)\n", out=out)
    assert it.failed == [] and it.passed == 3, out.getvalue()


def test_domain_info_knows_the_families():
    d = w.domain_info(w.besselY(0, z) + w.besselJ(2, z) + w.ellipticK(m) + w.erf(z) + w.airyAi(z))
    assert "unknown" not in d.kinds()
    assert w.ne(z, 0) in d.conditions() and w.ne(m, 1) in d.conditions()
    assert len(d.sets("cut")) == 2                         # Y_0 and K; J_2 (integer order) and erf, Ai have none
