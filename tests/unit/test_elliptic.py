"""Elliptic integrals and Carlson's symmetric forms (integration plan P1). Reference values from
Mathematica 14 (N[..., 25])."""

from decimal import Decimal, localcontext

import pytest

import wolfsymb as w

r, I = w.rational, w.I
t, m, n, x, y, z, p = w.symbols("t m n x y z p")
phi = t

VALUES = [  # expression, real part, imaginary part (Mathematica)
    (w.ellipticF(r(1, 2), r(1, 3)), "0.5068477562654311092036771", "0"),
    (w.ellipticE(r(1, 2), r(1, 3)), "0.4933153620147585052075140", "0"),
    (w.ellipticE(r(1, 3)), "1.430315257172219723922528", "0"),
    (w.ellipticPi(r(1, 5), r(1, 3)), "1.949551955631658720542950", "0"),
    (w.ellipticPi(r(1, 5), r(1, 2), r(1, 3)), "0.5152033821614138608507964", "0"),
    (w.ellipticF(2, r(1, 3)), "2.252095740018799899788775", "0"),                     # beyond pi/2
    (w.ellipticF(r(1, 2), 3), "0.5937846871543980218108812", "0"),                     # m > 1, below the pole
    (w.ellipticPi(2, r(1, 3)), "-0.1742753207526080486505627", "0"),                   # n > 1: principal value
    (w.ellipticPi(3, r(1, 2), r(1, 3)), "0.7390759949920960997078006", "0"),
    (w.ellipticF(1 + I, r(1, 3)), "0.8873205493939982580791049", "1.132389514228930601982291"),
    (w.ellipticPi(r(1, 2), 2, r(1, 3)), "3.476593394815241765430486", "0"),
    (w.ellipticE(5, r(1, 3)), "4.527361882901225940618986", "0"),
    (w.ellipticPi(r(1, 2), 5, r(1, 3)), "8.167531166420222078859941", "0"),
    (w.ellipticF(r(1, 2), -2), "0.4669341200195366498223153", "0"),
    (w.ellipticPi(-2, r(1, 3)), "0.9744840179267495832003095", "0"),
    (w.carlsonRF(1, 2, 3), "0.7269459354689081985395706", "0"),
    (w.carlsonRD(1, 2, 3), "0.2904602810289906442326534", "0"),
    (w.carlsonRJ(1, 2, 3, 4), "0.2398480997495677621758617", "0"),
    (w.carlsonRC(1, 2), "0.7853981633974483096156608", "0"),                           # pi/4
    (w.carlsonRG(1, 2, 3), "1.401847099990895099431352", "0"),
    (w.carlsonRC(2, -1), "0.6617680207599845789670526", "0"),                          # principal value
    (w.carlsonRJ(1, 2, 3, -4), "-0.2378676947299816283284465", "0"),                   # principal value
    (w.carlsonRF(-1, 2, 3 + I), "0.7926585955047534267185400", "-0.3674852820512125304672942"),
    (w.carlsonRC(-1, 2), "0.9068996821171089252970391", "-0.3801729981504731737655471"),
]


def near(a, b, digits=22):
    return abs(Decimal(a) - Decimal(b)) < Decimal(10) ** -digits * max(1, abs(Decimal(b)))


@pytest.mark.parametrize("e,re,im", VALUES, ids=[w.to_mathematica(v[0]) for v in VALUES])
def test_values_match_mathematica(e, re, im):
    v = w.evaluate(e, backend="arb", digits=25)
    assert near(v.real, re) and near(v.imag or "0", im)


POINT = {phi: r(2, 5), m: r(1, 4), n: r(1, 3), x: r(1, 2), y: r(3, 2), z: 2, p: r(5, 2)}
DERIVATIVES = [
    (w.ellipticF(phi, m), [phi, m]), (w.ellipticE(phi, m), [phi, m]), (w.ellipticPi(n, m), [n, m]),
    (w.ellipticPi(n, phi, m), [n, phi, m]), (w.carlsonRF(x, y, z), [x, y, z]), (w.carlsonRD(x, y, z), [x, y, z]),
    (w.carlsonRJ(x, y, z, p), [x, y, z, p]), (w.carlsonRC(x, y), [x, y]), (w.carlsonRG(x, y, z), [x, y, z]),
]


@pytest.mark.parametrize("f,vs", DERIVATIVES, ids=[str(d[0]) for d in DERIVATIVES])
def test_derivatives_agree_with_difference_quotients(f, vs):
    h = r(1, 10 ** 12)
    with localcontext() as c:
        c.prec = 50
        check_partials(f, vs, h)


def check_partials(f, vs, h):
    for v in vs:
        d = w.evaluate(w.substitute(w.diff(f, v), POINT), backend="arb", digits=30)
        up, dn = dict(POINT), dict(POINT)
        up[v], dn[v] = POINT[v] + h, POINT[v] - h
        q = (Decimal(w.evaluate(w.substitute(f, up), backend="arb", digits=40).real) -
             Decimal(w.evaluate(w.substitute(f, dn), backend="arb", digits=40).real)) / (2 * Decimal(10) ** -12)
        assert abs(Decimal(d.real) - q) < Decimal(10) ** -18, (f, v)


def test_shared_names_by_arity_and_mathematica_round_trip():
    assert w.ellipticE(m) != w.ellipticE(phi, m) and w.ellipticPi(n, m) != w.ellipticPi(n, phi, m)
    for e in (w.ellipticE(m), w.ellipticE(phi, m), w.ellipticPi(n, m), w.ellipticPi(n, phi, m), w.ellipticF(phi, m),
              w.carlsonRJ(x, y, z, p)):
        assert w.from_mathematica(w.to_mathematica(e)) == e
        assert w.parse(str(e)) == e
        assert w.deserialize(w.serialize(e)) == e
    assert w.to_mathematica(w.ellipticE(phi, m)) == "EllipticE[t, m]"


def test_trivial_values():
    assert w.ellipticF(0, m) == 0 and w.ellipticE(phi, 0) == phi and w.ellipticPi(n, 0, m) == 0
    assert w.ellipticPi(0, m) == w.ellipticK(m)


def test_latex():
    assert w.latex(w.ellipticF(phi, m)) == r"F\left(t \middle| m\right)"
    assert w.latex(w.carlsonRF(x, y, z)) == r"R_{F}\left(x, y, z\right)"


u, g2, g3 = w.symbols("u g2 g3")
JW_VALUES = [  # Mathematica 14, N[..., 25]
    (w.jacobiSN(r(2, 3), r(1, 3)), "0.6065236256242167909489289", "0"),
    (w.jacobiAmplitude(7, r(1, 3)), "6.347502987707215054581126", "0"),                 # beyond the first period
    (w.jacobiAmplitude(1 + 2 * I, r(1, 3)), "1.550302720996140528033699", "1.384219051743766203711596"),
    (w.jacobiAmplitude(-7, r(9, 10)), "-4.461179017726675782745494", "0"),
    (w.jacobiSN(1 + 2 * I, 3), "0.6437058000320983231822781", "-0.0004064943183688468641993982"),   # m > 1
    (w.weierstrassP(r(1, 2), 2, 3), "4.031760856425881476808837", "0"),                 # one real root
    (w.weierstrassP(r(3, 5), 4, 0), "2.850402347929902487224547", "0"),                 # three real roots
    (w.weierstrassP(r(1, 2), 4, 1), "4.052448604536339335569934", "0"),                 # real roots, g3 != 0
    (w.weierstrassPPrime(r(1, 2), 4, 1), "-15.77951063438740737728291", "0"),
    (w.weierstrassP(r(1, 2) + I, 1 + I, -2), "-0.5339707231148407548780013", "-0.5178140204888136184308723"),
    (w.weierstrassPPrime(r(1, 2), 2, 3), "-15.84560225968930544235882", "0"),
    (w.weierstrassZeta(r(1, 2), 2, 3), "1.995159293960800161625958", "0"),
    (w.weierstrassSigma(r(1, 2), 2, 3), "0.4997116317492310657334440", "0"),
]


@pytest.mark.parametrize("e,re,im", JW_VALUES, ids=[w.to_mathematica(v[0]) for v in JW_VALUES])
def test_jacobi_and_weierstrass_values(e, re, im):
    v = w.evaluate(e, backend="arb", digits=25)
    assert near(v.real, re) and near(v.imag or "0", im)


def test_jacobi_and_weierstrass_derivatives():
    pt = {u: r(7, 10), m: r(2, 5), g2: 2, g3: 3}
    with localcontext() as c:
        c.prec = 50
        h = r(1, 10 ** 12)
        for f, vs in [(w.jacobiSN(u, m), [u, m]), (w.jacobiCN(u, m), [u, m]), (w.jacobiDN(u, m), [u, m]),
                      (w.jacobiAmplitude(u, m), [u, m]), (w.weierstrassP(u, g2, g3), [u]),
                      (w.weierstrassPPrime(u, g2, g3), [u]), (w.weierstrassZeta(u, g2, g3), [u]),
                      (w.weierstrassSigma(u, g2, g3), [u])]:
            for v in vs:
                d = w.evaluate(w.substitute(w.diff(f, v), pt), backend="arb", digits=30)
                up, dn = dict(pt), dict(pt)
                up[v], dn[v] = pt[v] + h, pt[v] - h
                q = (Decimal(w.evaluate(w.substitute(f, up), backend="arb", digits=40).real) -
                     Decimal(w.evaluate(w.substitute(f, dn), backend="arb", digits=40).real)) / (2 * Decimal(10) ** -12)
                assert abs(Decimal(d.real) - q) < Decimal(10) ** -18, (f, v)


def test_weierstrass_mathematica_form_and_inverse_jacobi():
    e = w.weierstrassP(u, g2, g3)
    assert w.to_mathematica(e) == "WeierstrassP[u, {g2, g3}]" and w.from_mathematica("WeierstrassP[u, {g2, g3}]") == e
    assert w.from_mathematica("InverseJacobiSN[x, m]") == w.ellipticF(w.asin(x), m)
    assert w.latex(w.jacobiSN(u, m)) == r"\operatorname{sn}\left(u \middle| m\right)"
    # p'^2 = 4 p^3 - g2 p - g3 at a point
    pt = {u: r(3, 10), g2: 2, g3: 3}
    lhs = w.weierstrassPPrime(u, g2, g3) ** 2 - 4 * w.weierstrassP(u, g2, g3) ** 3 + g2 * w.weierstrassP(u, g2, g3) + g3
    assert abs(Decimal(w.evaluate(w.substitute(lhs, pt), backend="arb", digits=30).real)) < Decimal(10) ** -20


def test_carlson_forms_and_gradshteyn_ryzhik_conventions():
    from wolfsymb.elliptic import GR, to_carlson
    for e in (w.ellipticK(r(1, 3)), w.ellipticE(r(1, 3)), w.ellipticPi(r(1, 5), r(1, 3)), w.ellipticF(r(1, 2), r(1, 3)),
              w.ellipticE(5, r(1, 3)), w.ellipticPi(r(1, 2), 5, r(1, 3)), w.ellipticPi(r(1, 5), -4, r(1, 3)),
              w.ellipticF(1 + I, r(1, 3)), w.ellipticE(r(1, 2), 3)):
        c = to_carlson(e)
        assert not any(f in str(c) for f in ("ellipticF", "ellipticE", "ellipticPi", "ellipticK"))
        a, b = w.evaluate(e, backend="arb", digits=25), w.evaluate(c, backend="arb", digits=25)
        assert near(a.real, b.real) and near(a.imag or "0", b.imag or "0")
    pw = to_carlson(w.ellipticF(t, m))                               # symbolic amplitude: valid range kept
    assert pw.kind == "call" and pw.name == "piecewise"
    k = w.symbol("k")
    assert GR.F(t, k) == w.ellipticF(t, k ** 2) and GR.Pi(t, n, k) == w.ellipticPi(n, t, k ** 2)
    assert GR.D(t, k) == (w.ellipticF(t, k ** 2) - w.ellipticE(t, k ** 2)) / k ** 2


def test_complete_integrals_expand_at_zero_parameter():
    # K = pi/2 (1 + m/4 + 9 m^2/64 + 25 m^3/256 + ...), E = pi/2 (1 - m/4 - 3 m^2/64 - ...); the derivative rules divide by m
    pi = w.pi
    assert w.series(w.ellipticK(m), m, 0, 3).normal() == pi / 2 + pi * m / 8 + 9 * pi * m ** 2 / 128 + 25 * pi * m ** 3 / 512
    assert w.series(w.ellipticE(m ** 2), m, 0, 5).normal() == pi / 2 - pi * m ** 2 / 8 - 3 * pi * m ** 4 / 128
