"""Mixed and directional parameter derivatives of q+1Fq beyond the unit disk (gap 2; hypergeom.pderiv): the block
system of the derivative family transported by the certified Pfaffian transport. Checked against Mathematica
(fixture, 33-35 digits), Arb's polarization inside the disk (an independent route), the single-parameter annihilator
route, and the polarization identity between the mixed and the directional initial data."""

import json
from fractions import Fraction as R
from pathlib import Path

import mpmath as mp
import pytest

from wolfsymb import diff, hyper, hyper_eval
from wolfsymb import evaluate, rational, substitute, symbol, symbols
from wolfsymb.hypergeom.continuation import CBall, QQi, hyper_spec
from wolfsymb.hypergeom.epsilon import _derivative_node, hyper_parameter_series, pfq_parameter_derivative
from wolfsymb.hypergeom.pderiv import pfq_directional_series, pfq_mixed_derivative

FIX = json.loads((Path(__file__).parents[1] / "fixtures" / "hypergeom" / "pfq_mixed_derivatives.json").read_text())
A = [R(1, 3), R(1, 2), R(1, 4)]
B = [R(3, 2), R(7, 4)]


@pytest.mark.parametrize("case", FIX["cases"])
def test_mixed_derivatives_against_mathematica(case):
    a = [R(x) for x in case["a"]]
    b = [R(x) for x in case["b"]]
    z = QQi(R(case["z"][0]), R(case["z"][1]))
    v = pfq_mixed_derivative(a, b, z, case["mu"], case["nu"], digits=30)
    with mp.workdps(50):
        ref = mp.mpc(mp.mpf(case["value"][0]), mp.mpf(case["value"][1]))
        assert v.accuracy_digits() >= 30
        assert abs(v.to_mpc(50) - ref) < mp.mpf(10) ** -32 * abs(ref)


def test_inside_the_disk_agrees_with_arb_polarization():
    spec = hyper_spec(([rational(1, 3), rational(1, 2), rational(1, 4)], [rational(3, 2), rational(7, 4)]))
    z = QQi(R(2, 5), R(2, 5))
    for mu, nu in [([1, 1, 0], [0, 0]), ([2, 1, 0], [0, 1])]:
        v = pfq_mixed_derivative(A, B, z, mu, nu, digits=25)
        ref = evaluate(_derivative_node(spec, mu, nu, z.expr()), backend="arb", digits=25)
        assert v.agrees(complex(ref), 14) and v.accuracy_digits() >= 25


def test_single_parameter_route_and_polarization_identity():
    z = QQi(2)
    d2 = pfq_mixed_derivative(A, B, z, [2, 0, 0], [0, 0], digits=25)
    d1 = pfq_mixed_derivative(A, B, z, [1, 0, 0], [0, 0], digits=25)
    assert d1.overlaps(pfq_parameter_derivative(A, B, z.expr(), ("a", 0), 1, digits=25))   # the R_1 route (~5 s)
    dab = pfq_mixed_derivative(A, B, z, [1, 1, 0], [0, 0], digits=25)
    s11 = pfq_directional_series(A, B, z, [1, 1, 0, 0, 0], 2, digits=25)[2]
    s10 = pfq_directional_series(A, B, z, [1, 0, 0, 0, 0], 2, digits=25)[2]
    s01 = pfq_directional_series(A, B, z, [0, 1, 0, 0, 0], 2, digits=25)[2]
    assert dab.overlaps(s11 - s10 - s01)          # d_a d_b F = [t^2](F(a+t, b+t) - F(a+t) - F(b+t))
    assert d2.overlaps(s10 * CBall(2))


def test_z_derivative_and_planner_route():
    a_, b_ = symbols("aa bb")
    F = hyper([a_, b_, rational(1, 4)], [rational(3, 2), rational(7, 4)], 2)
    D = substitute(diff(diff(F, a_), b_), {a_: rational(1, 3), b_: rational(1, 2)})
    r = hyper_eval(D, digits=20)
    assert r.method == "parameter_derivative" and r.trust == "numerically_enclosed"
    assert abs(complex(r.value) - complex(0.28359264976355668, -0.28966264603561336)) < 1e-15
    # d/dz d/da at z = 2 against the derivative of the a-series in z (finite difference of certified values)
    v = pfq_mixed_derivative(A, B, QQi(2), [1, 0, 0], [0, 0], digits=20, kz=1)
    h = R(1, 10 ** 8)
    up = pfq_mixed_derivative(A, B, QQi(2 + h), [1, 0, 0], [0, 0], digits=25)
    dn = pfq_mixed_derivative(A, B, QQi(2 - h), [1, 0, 0], [0, 0], digits=25)
    fd = (complex(up) - complex(dn)) / (2e-8)
    assert abs(complex(v) - fd) < 1e-7 * abs(fd)


def test_epsilon_series_beyond_the_disk():
    """The eps-coefficients of 3F2(1/3 + e, 1/2 + 2e, 1/4; 3/2 - e, 7/4; z) at |z| >= 1 (hyper_parameter_series used
    to need |z| < 1) agree with mpmath's Taylor coefficients."""
    e = symbol("e")
    F = hyper([rational(1, 3) + e, rational(1, 2) + 2 * e, rational(1, 4)], [rational(3, 2) - e, rational(7, 4)], -3)
    val, cs = hyper_parameter_series(F, e, 3, digits=20)
    assert val == 0 and len(cs) == 4
    with mp.workdps(30):
        ref = mp.taylor(lambda t: mp.hyper([mp.mpf(1) / 3 + t, mp.mpf(1) / 2 + 2 * t, mp.mpf(1) / 4],
                                           [mp.mpf(3) / 2 - t, mp.mpf(7) / 4], -3), 0, 3)
        for c, rr in zip(cs, ref):
            assert c.agrees(rr, 18)
