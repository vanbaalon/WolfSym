"""HG-06: poles in parameters, regularization, parameter Laurent jets and resonant limits
(docs/hypergeom-contract.md; HGE §4.2, §6.1-6.2, §12.2, §12.7)."""

import mpmath as mp
import pytest

import wolfsymb as w
from wolfsymb.errors import ParameterPole, ResonanceNeedsLimit
from wolfsymb.hypergeom import hyper_family, hyper_laurent, hyper_parameter_limit, hyper_poles
from wolfsymb.hypergeom.poles import connection_formula
from wolfsymb.hypergeom.system import to_mp

R = w.rational
a, b, c, z = w.symbols("a b c z")
F21 = hyper_family([a, b], [c], z)
HEADS = hasattr(w, "hypergeometric2F1")


def mpv(x):
    return to_mp(w.api._as_expr(x))


# ---------------------------------------------------------------------------------------------- classification


def test_generic_lower_parameter_poles_hge_12_2():
    P = hyper_poles(F21, wrt=c)
    assert P.has_generic_pole_at(0) and P.has_generic_pole_at(-3)
    assert P.at(R(1, 2)).kind == "Regular"
    cl = P.at(0)
    assert cl.kind == "Pole" and cl.order == 1
    assert {str(d) for d in cl.conditions} == {"a ∈ ℤ≤0", "b ∈ ℤ≤0"}       # generic, not unconditional
    assert hyper_poles(hyper_family([1, 1], [c], z), wrt=c).has_generic_pole_at(0)
    assert len(P.families) == 1 and P.families[0].order == 1


def test_terminating_upper_parameter_cancels_poles():
    P = hyper_poles(hyper_family([-2, b], [c], z), wrt=c)
    assert P.at(-1).kind == "Pole"            # (c)_n vanishes for n = 2 <= degree 2
    assert P.at(-2).kind == "Regular"         # the series stops at degree 2 before (c)_3 = 0
    assert P.at(-5).kind == "Regular"


def test_removable_double_and_regularized():
    assert hyper_poles(hyper_family([c, b], [c], z), wrt=c).at(-1).kind == "Removable"
    cl = hyper_poles(hyper_family([a, b], [c, c + 1], z), wrt=c).at(-2)
    assert cl.kind == "Pole" and cl.order == 2
    assert hyper_poles(hyper_family([a, b], [c], z, regularized=True), wrt=c).at(0).kind == "Regular"
    # an upper parameter moving with c cancels: 2F1(c - 1, b; c; z) at c = 0: (c - 1)_n has no zero at
    # c = 0 for n >= 1 except ... (c - 1 = -1): its zero at n >= 2 cancels the lower zero from n >= 2
    cl = hyper_poles(hyper_family([c - 1, b], [c], z), wrt=c).at(0)
    assert cl.kind == "Pole" and cl.order == 1


def test_residue_closed_form():
    cl = hyper_poles(F21, wrt=c).at(0)
    r = cl.residue
    assert str(r.factor) == "a * b * z"
    assert [str(x) for x in r.family.upper] == ["a + 1", "b + 1"] and [str(x) for x in r.family.lower] == ["2"]
    # residue at c = -2: (a)_3 (b)_3 z^3 / (2! 3!) 2F1(a + 3, b + 3; 4; z)
    r2 = hyper_poles(F21, wrt=c).at(-2).residue
    assert w.together(r2.factor - w.expand(a * (a + 1) * (a + 2) * b * (b + 1) * (b + 2)) * z ** 3 / 12) == 0


# ---------------------------------------------------------------------------------------------- limits


def test_ordinary_pole_raises_regularized_is_finite():
    with pytest.raises(ParameterPole) as ei:
        hyper_parameter_limit(F21, {c: 0})
    assert ei.value.data["order"] == 1
    lim = hyper_parameter_limit(hyper_family([a, b], [c], z, regularized=True), {c: 0})
    assert lim.kind == "Regular"
    # DLMF 15.2.3_5: lim F~ = a b z F~(a + 1, b + 1; 2; z), never silently the ordinary function
    mp.mp.dps = 110
    A, B, Z = mp.mpf(1) / 3, mp.mpf(2) / 7, mp.mpf(1) / 2
    v = lim.numeric({a: R(1, 3), b: R(2, 7)}, z=R(1, 2), dps=100)
    eps = mp.mpf(10) ** -120
    with mp.workdps(260):
        ref = mp.hyp2f1(A, B, eps, Z) * mp.rgamma(eps)
    assert abs(v - ref) < mp.mpf(10) ** -100
    if HEADS:      # the heads' certified value of 2F1~(a, b; 0; z) (Arb)
        ball = w.evaluate(w.hypergeometric2F1Regularized(R(1, 3), R(2, 7), 0, R(1, 2)), backend="arb", digits=100)
        assert abs(mp.mpf(ball.real) - v) < mp.mpf(10) ** -98


def test_regularized_1_1_0_hge_12_2():
    """hyper([1, 1], [0], x, regularized=True): 0 at x = 0, derivative 1 there."""
    lim = hyper_parameter_limit(hyper_family([1, 1], [c], z, regularized=True), {c: 0})
    ser = lim.series(4)
    assert w.substitute(ser, {z: 0}) == 0
    assert w.substitute(w.diff(ser, z), {z: 0}) == 1
    if HEADS:
        e = lim.value if isinstance(lim.value, w.Expr) else lim.value.head()
        assert w.substitute(w.diff(e, z), {z: 0}) == 1


def test_removable_limit_is_the_cancelled_series():
    lim = hyper_parameter_limit(hyper_family([c, b], [c], z), {c: -1})
    assert lim.kind == "Removable"
    expect = 1 + b * z + b * (b + 1) / 2 * z ** 2 + b * (b + 1) * (b + 2) / 6 * z ** 3
    assert w.together(lim.series(4) - expect) == 0


# ---------------------------------------------------------------------------------------------- jets


def test_laurent_jet_c_to_zero_100_digits():
    jet = hyper_laurent(F21, parameter=c, around=0, order=2)
    assert jet.pole_order == 1
    if HEADS:
        assert w.together(jet[-1].closed_form - a * b * z * w.hypergeometric2F1(a + 1, b + 1, 2, z)) == 0
    vals = {a: R(1, 3), b: R(2, 7)}
    v = jet.evaluate(vals, z=R(1, 2), dps=100)
    cauchy = jet._eval_cauchy({**vals, z: R(1, 2)}, 100)        # an independent route
    for j in range(-1, 3):
        assert abs(v[j] - mp.re(cauchy[j])) < mp.mpf(10) ** -100 * max(1, abs(v[j]))
    # the residue against its closed form
    with mp.workdps(120):
        res = mp.mpf(1) / 3 * mp.mpf(2) / 7 / 2 * mp.hyp2f1(mp.mpf(4) / 3, mp.mpf(9) / 7, 2, mp.mpf(1) / 2)
    assert abs(v[-1] - res) < mp.mpf(10) ** -100
    # exact coefficient series and the general term
    assert w.together(jet[-1].series(3) - (a * b * z + a * (a + 1) * b * (b + 1) / 2 * z ** 2)) == 0
    assert "polygamma" in w.to_text(jet[0].general_term)


def test_laurent_jet_beyond_the_unit_disk_cauchy():
    G = hyper_family([R(1, 3), R(1, 5)], [c], z)
    jet = hyper_laurent(G, c, -1, order=1)
    v = jet.evaluate(z=-3, dps=40)            # |z| > 1: Cauchy integral over the parameter circle
    with mp.workdps(80):
        f = lambda e: mp.hyp2f1(mp.mpf(1) / 3, mp.mpf(1) / 5, -1 + e, -3)  # noqa: E731
        e0 = mp.mpf(10) ** -30
        # residue ~ e f(e) at tiny e
        assert abs(mp.re(v[-1]) - e0 * f(e0)) < mp.mpf(10) ** -25


def test_gauss_jet_exact_and_zero_balanced_rejected():
    jet = hyper_laurent(hyper_family([a, b], [c], 1), parameter=c, around=a + b + 1, order=1)
    g0 = jet[0].closed_form
    assert w.together(g0 - w.gamma(a + b + 1) / (w.gamma(a + 1) * w.gamma(b + 1))) == 0
    assert "polygamma" in w.to_text(jet[1].closed_form)
    vals = {a: R(1, 3), b: R(2, 7)}
    v = jet.evaluate(vals, dps=40)
    with mp.workdps(60):
        A, B = mp.mpf(1) / 3, mp.mpf(2) / 7
        d = mp.diff(lambda cc: mp.hyp2f1(A, B, cc, 1), A + B + 1)
    assert abs(v[1] - d) < mp.mpf(10) ** -35
    # HGE §12.7: a zero-balanced 2F1 at z = 1 is not given a finite Gauss quotient value
    with pytest.raises(ParameterPole):
        hyper_laurent(hyper_family([R(1, 3), R(2, 7)], [c], 1), parameter=c, around=R(13, 21), order=0)


def test_terminating_jet_is_exact():
    jet = hyper_laurent(hyper_family([-2, b], [c], z), parameter=c, around=-1, order=0)
    assert jet.pole_order == 1
    # (c)_2 = c (c + 1): the residue at c = -1 comes from the z^2 term: (-2)_2 (b)_2 / (2! * (-1)) z^2
    assert w.together(jet[-1].closed_form - (-(b * (b + 1)) * z ** 2)) == 0


# ---------------------------------------------------------------------------------------------- resonance


@pytest.mark.parametrize("m", [0, 1, 2, -1, -2])
def test_resonant_limit_at_one_100_digits(m):
    lim = hyper_parameter_limit(F21, constraint=c - a - b, value=m)
    assert lim.has_valid_combined_laurent_expansion
    assert max(lim.part_pole_orders) >= 1             # the two parts are individually singular
    v = lim.evaluate(z=R(7, 10), values={a: R(1, 3), b: R(2, 7)}, dps=110)
    with mp.workdps(160):
        A, B = mp.mpf(1) / 3, mp.mpf(2) / 7
        ref = mp.hyp2f1(A, B, A + B + m, mp.mpf(7) / 10)
    assert abs(v - ref) / abs(ref) < mp.mpf(10) ** -105


def test_resonant_limit_values_form_and_logarithm():
    lim = hyper_parameter_limit(F21, {c: a + b + 1}, at=1)
    assert "log" in w.to_text(lim.expr(3))
    # DLMF 15.8.10 (m = 1), the coefficient of (z - 1)^1 log(1 - z): -1/(Γ(a)Γ(b)) * Γ(a + b + 1) * 1/(0! 1!)
    t1 = lim.term(1)
    LL = w.symbol("LL")
    k = w.together(w.diff(w.replace(t1, w.log(1 - z), LL), LL))
    vals = {a: R(1, 3), b: R(2, 7)}
    with mp.workdps(40):
        A, B = mp.mpf(1) / 3, mp.mpf(2) / 7
        expect = mp.gamma(A + B + 1) / (mp.gamma(A) * mp.gamma(B))     # (z-1)^1 = -(1-z): sign absorbed
        got = mpv(w.substitute(k, vals))
        assert abs(abs(got) - expect) < mp.mpf(10) ** -30


def test_naive_connection_formula_fails_where_the_combined_limit_succeeds():
    A, B, m = mp.mpf(1) / 3, mp.mpf(2) / 7, 1
    zz = mp.mpf(7) / 10
    lim = hyper_parameter_limit(F21, constraint=c - a - b, value=m)
    with mp.workdps(160):
        ref = mp.hyp2f1(A, B, A + B + m, zz)

    def naive(cc, dps):
        with mp.workdps(dps):
            ww = 1 - zz
            t1 = mp.gamma(cc) * mp.gamma(cc - A - B) / (mp.gamma(cc - A) * mp.gamma(cc - B)) * \
                mp.hyp2f1(A, B, A + B - cc + 1, ww)
            t2 = ww ** (cc - A - B) * mp.gamma(cc) * mp.gamma(A + B - cc) / (mp.gamma(A) * mp.gamma(B)) * \
                mp.hyp2f1(cc - A, cc - B, cc - A - B + 1, ww)
            return t1 + t2

    # at resonance (to working precision) the separate terms are Gamma poles: the sum is garbage or fails
    try:
        v = naive(A + B + m, 110)
        bad = (not mp.isfinite(v)) or abs(v - ref) / abs(ref) > mp.mpf(10) ** -5
    except (ZeroDivisionError, ValueError):
        bad = True
    assert bad
    # near resonance (delta = 1e-60) at 110 digits: about 60 digits lost by cancellation
    with mp.workdps(110):
        vn = naive(A + B + m + mp.mpf(10) ** -60, 110)
    assert abs(vn - ref) / abs(ref) > mp.mpf(10) ** -70
    v = lim.evaluate(z=R(7, 10), values={a: R(1, 3), b: R(2, 7)}, dps=110)
    assert abs(v - ref) / abs(ref) < mp.mpf(10) ** -105
    with pytest.raises(ResonanceNeedsLimit):
        connection_formula(hyper_family([R(1, 3), R(2, 7)], [R(1, 3) + R(2, 7) + 1], z))


def test_generic_connection_formula():
    G = hyper_family([R(1, 3), R(2, 7)], [R(5, 4)], z)
    parts = connection_formula(G)
    mp.mp.dps = 40
    zz = R(7, 10)
    tot = 0
    for coef, power, fam in parts:
        tot += mpv(coef) * mpv(w.substitute(power, {z: zz})) * fam.numeric({z: zz}, dps=40)
    ref = mp.hyp2f1(mp.mpf(1) / 3, mp.mpf(2) / 7, mp.mpf(5) / 4, mp.mpf(7) / 10)
    assert abs(tot - ref) < mp.mpf(10) ** -35


def test_resonant_limit_at_infinity():
    lim = hyper_parameter_limit(F21, constraint=b - a, value=2)
    assert lim.has_valid_combined_laurent_expansion
    for zz in (w.number(-3), w.number(-5) + 2 * w.I):
        v = lim.evaluate(z=zz, values={a: R(1, 3), c: R(2, 7)}, dps=60)
        with mp.workdps(100):
            A = mp.mpf(1) / 3
            ref = mp.hyp2f1(A, A + 2, mp.mpf(2) / 7, mpv(zz))
        assert abs(v - ref) / abs(ref) < mp.mpf(10) ** -58


def test_resonant_delta_jet():
    """order=1: the delta^1 coefficient is d/dc F at c = a + b + 1."""
    lim = hyper_parameter_limit(F21, constraint=c - a - b, value=1, order=1)
    v1 = lim.evaluate(z=R(7, 10), values={a: R(1, 3), b: R(2, 7)}, dps=40, j=1)
    with mp.workdps(80):
        A, B = mp.mpf(1) / 3, mp.mpf(2) / 7
        d = mp.diff(lambda cc: mp.hyp2f1(A, B, cc, mp.mpf(7) / 10), A + B + 1)
    assert abs(v1 - d) < mp.mpf(10) ** -35
