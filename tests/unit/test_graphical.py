"""Graphical functions in D = 4 and phi^4 periods (cpp/feynman/graphical, wolfsymb.graphical)."""
from math import factorial as F

import mpmath as mp
import pytest

import wolfsymb as ws
from wolfsymb import citations, parse
from wolfsymb.errors import UnsupportedDomainError
from wolfsymb.graphical import graphical_append, graphical_function, phi4_period


def zero(e):
    return str(ws.zeta_reduce(ws.expand(ws.together(e)))) == "0"


def num(e, z="3/10+7/10*I"):
    return complex(ws.evaluate(ws.substitute(e, {parse("z"): parse(z)}), backend="arb", digits=20))


def circulant(n, *ks):
    return [(i, (i + k) % n) for i in range(n) for k in ks]


@pytest.mark.parametrize("L", [1, 2, 3])
def test_ladders(L):  # Usyukina, Davydychev
    e = [("v1", "1")] + [(f"v{i}", "0") for i in range(1, L + 1)] + [(f"v{i}", f"v{i+1}") for i in range(1, L)] + [(f"v{L}", "z")]
    z = mp.mpc("0.3", "0.7")
    zb, lg = mp.conj(z), mp.log(abs(z) ** 2)
    ref = sum((-1) ** r * mp.mpf(F(2 * L - r)) / (F(r) * F(L - r) * F(L)) * lg ** r * (mp.polylog(2 * L - r, z) - mp.polylog(2 * L - r, zb))
              for r in range(L + 1)) / (z - zb)
    assert abs(num(graphical_function(e)) - complex(ref)) < 1e-10


def test_label_symmetry():  # the star is symmetric in 0, 1, z; here the ladder with the hub at 1 or at 0: z -> 1 - z
    hub0 = graphical_function([("a", "0"), ("a", "1"), ("a", "b"), ("b", "0"), ("b", "z")])
    hub1 = graphical_function([("a", "1"), ("a", "0"), ("a", "b"), ("b", "1"), ("b", "z")])
    assert abs(num(hub1) - num(hub0, "7/10-7/10*I")) < 1e-14
    hubz = graphical_function([("a", "z"), ("a", "1"), ("a", "b"), ("b", "z"), ("b", "0")])  # needs a permutation
    z = 0.3 + 0.7j   # F(0, 1, z) with hub z: |1 - z|^(-2) hub0(z/(z - 1)), weight 5 - 4 = 1
    w = parse("(3/10+7/10*I)/(-7/10+7/10*I)")
    assert abs(num(hubz) - complex(ws.evaluate(ws.substitute(hub0, {parse("z"): w}), backend="arb", digits=20)) / abs(1 - z) ** 2) < 1e-12


def test_append_is_the_inverse_of_the_laplacian():
    f = graphical_append(parse("1/(z*zb*(z-1)*(zb-1))"), zbar="zb")
    assert zero(f - graphical_function([("v", "0"), ("v", "1"), ("v", "z")], zbar="zb"))


def test_periods():
    assert zero(phi4_period([(1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]) - parse("6*zeta(3)"))
    for n, v in ((6, "20*zeta(5)"), (7, "441*zeta(7)/8"), (8, "168*zeta(9)")):  # zigzags, completed
        assert zero(phi4_period(circulant(n, 1, 2)) - parse(v))
    cut = [(a, b) for a in (0, 1, 2) for b in (3, 4, 5, 6)] + [(3, 4), (5, 6)]  # factorises at the vertices 0, 1, 2
    assert zero(phi4_period(cut) - parse("36*zeta(3)^2"))


def test_errors_and_citations():
    for e, code in ((circulant(8, 1, 3), "E_NOT_CONSTRUCTIBLE"), ([(1, 2), (1, 2), (1, 3), (2, 4), (3, 4), (3, 4)], "E_DIVERGENT"),
                    ([(1, 2), (2, 3), (3, 4)], "E_UNSUPPORTED_DOMAIN")):
        with pytest.raises(UnsupportedDomainError) as ex:
            phi4_period(e)
        assert ex.value.code == code
    with citations.track() as c:
        phi4_period(circulant(5, 1, 2))
    assert {"Schnetz2010census", "Schnetz2014graphical"} <= set(c.keys)
