"""Exact eta-series packets (wolfsymb.eta.EtaSeries; C++ cpp/eta/packet.hpp)."""

import pytest

from wolfsymb import I, api, symbol
from wolfsymb.eta import EtaAlgebra, eta, zeta_max_weight, zeta_stats


@pytest.fixture(scope="module")
def E():
    return EtaAlgebra(symbol("u"))


def mma(x):
    return api.to_mathematica(x)


def test_taylor_matches_the_generic_expansion(E):
    u = E.u
    for word, m in [([3, 2], 1), ([2, 3], 2), ([1, 2], 1)]:
        new = E.taylor(word, m, 4)
        old = E.small_u(eta(u + m * I, *word), order=4)
        assert [mma(c) for c in new.coefficients()] == [mma(old.coefficient(k)) for k in range(5)]


def test_poles_and_valuation(E):
    s = E.taylor([2], 0, 2)
    assert s.valuation == -2 and s.end == 3
    assert [mma(c) for c in s.coefficients()] == ["1", "0", "-Pi^2/6", "-2*I*Zeta[3]", "Pi^4/30"]


def test_arithmetic_agrees_with_laurent(E):
    u = E.u
    a, b = E.taylor([2], 0, 6), E.taylor([3], 1, 8)
    prod = (a * b).truncate(3)
    direct = E.laurent(eta(u, 2) * eta(u + I, 3), 2)
    assert prod.valuation == direct.valuation and prod.end == direct.end
    assert [mma(c) for c in prod.coefficients()] == [mma(c) for c in direct.coefficients()]
    q = E.laurent(1 / (1 + u * eta(u + I, 2)), 4)
    one = E.laurent(1 + u * eta(u + I, 2), 4)
    assert [mma(c) for c in (q * one).coefficients()] == ["1", "0", "0", "0", "0"]
    f = E.laurent(u * eta(u + I, 3), 5)
    back = f.exp().log()
    assert back.end == f.end
    assert all(mma(back.coefficient(k)) == mma(f.coefficient(k)) for k in range(0, f.end))


def test_depth_plan_and_weight_cap(E):
    u = E.u
    plan = E.depth_plan(eta(u, 2) * eta(u + I, 3), 2)
    assert [(e["word"], e["shift"], e["order"]) for e in plan["entries"]] == [((2,), 0, 2), ((3,), 1, 4)]
    assert plan["exact"] and plan["max_weight_needed"] == 7
    capped = E.laurent(eta(u, 2) * eta(u + I, 3), 2, max_weight=6)
    assert mma(capped.coefficient(2)) == "0"
    assert capped.max_term_weight() <= 6


def test_unreduced_then_reduced(E):
    u = E.u
    raw = E.laurent(eta(u, 2) * eta(u + I, 3, 2), 1, reduce=False)
    red = E.laurent(eta(u, 2) * eta(u + I, 3, 2), 1)
    assert [mma(c) for c in raw.reduce().coefficients()] == [mma(c) for c in red.coefficients()]


def test_zhukovsky(E):
    f0 = E.from_coefficients(2, [1, 0, 0, 0, 0])   # w^2 + O(w^7)
    f1 = E.from_coefficients(0, [0] * 7)
    g = E.zhukovsky([f0, f1], 1)
    assert mma(g[1].coefficient(0)) == "2"


def test_self_checks_and_stats(E):
    s = E.taylor([3, 2], 1, 5)
    assert s.check([3, 2], 1) < 1e-25
    assert zeta_max_weight() == 20
    st = zeta_stats()
    assert st["eta_series_requests"] >= 1 and st["max_weight"] == 20


def test_regularised_reduction():
    T = symbol("T")
    assert mma(api.zeta_reduce(api.mzv(1, 1), regularization="shuffle", T=T)) == "T^2/2"
    assert mma(api.zeta_reduce(api.mzv(1, 1), regularization="stuffle", T=T)) == "T^2/2 - Pi^2/12"
    with pytest.raises(Exception) as ex:
        api.zeta_reduce(api.mzv(1, 2))
    assert getattr(ex.value, "code", "") == "E_ETA_DIVERGENT"


def test_one_version_everywhere():
    import wolfsymb
    from wolfsymb import _core
    assert _core.version() == wolfsymb.__version__ == "0.4.0"
