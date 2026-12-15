"""Single-valued HPLs (wolfsymb.hpl_algebra; C++ cpp/polylog/svhpl): reduction, maps, conjugation, values,
expansions, Koba-Nielsen shifts, nested sums, the regularised zeta(n + 2 eps, b) and the Mathematica bridge."""
import itertools

import pytest

import wolfsymb as ws
from wolfsymb import parse, symbols
from wolfsymb.hpl_algebra import (canonical_word, hpl_coefficient, is_single_valued, kn_crossing, kn_shift,
                                  kn_symmetrize, nones, sv_at_one, sv_coefficients, sv_diagonal,
                                  sv_expansion_at_zero, sv_reduce, sv_rewrite, sv_series, sv_transform,
                                  sv_transform_table, svhpl, word_orbit, zeta_reg, zsum_generating, zsum_stuffle)
from wolfsymb.mathematica_bridge import Session

z, s, t, n, eps, L = symbols("z s t n eps L")


def same(a, b):
    return str(ws.together(ws.zeta_reduce(ws.expand(a - b)))) == "0"


def test_conventions():
    assert same(svhpl([0, 1], z, "G"), -svhpl([0, 1], z))
    assert sv_coefficients(parse("svmpl(z, 0, 1)*svmpl(z, 1)"), z, "G") == {(0, 1, 1): 2, (1, 0, 1): 1}
    assert nones([1, 0, 1]) == 2
    assert sv_reduce(parse("svmpl(z, 1, 0)"), z) == -parse("svhpl(z, 1, 0)")


def test_reduction_with_explicit_zbar():
    zb = parse("zb")
    e = svhpl([0, 0, 1, 1], z, zbar=zb)
    assert sv_reduce(e, z, zbar=zb) == parse("svhpl(z, 0, 0, 1, 1)")
    assert not is_single_valued(parse("hpl(z, 0, 1) + hpl(zb, 1, 0)"), z, zbar=zb)


def test_conjugation_table_to_weight_nine_is_an_involution():
    words = [w for k in range(1, 10) for w in itertools.product((0, 1), repeat=k)]
    tab = {w: sv_transform_table(w, "conj", "G") for w in words}
    for w in words:
        acc = {}
        for v, c in tab[w].items():
            for u, d in tab[v].items():
                acc[u] = acc.get(u, 0) + c * d
        acc = {u: c for u, c in acc.items() if str(ws.zeta_reduce(ws.expand(c))) != "0"}
        assert list(acc) == [w] and str(acc[w]) == "1", w
    assert tab[(1, 0, 1, 1)] == {(1,): 6 * parse("zeta(3)"), (1, 1, 0, 1): 1}


def test_transform_and_rewrite():
    assert same(sv_transform([0, 0, 1, 1], z, "conj"), parse("svhpl(z, 1, 1, 0, 0) - 2*zeta(3)*svhpl(z, 1)"))
    assert same(sv_rewrite(parse("svhpl(1/(1 - z), 0, 1)"), z), sv_transform([0, 1], z, "1/(1-z)"))


def test_values_and_expansions():
    assert same(sv_at_one([0, 1, 0]), parse("-4*zeta(3)"))
    assert str(sv_at_one([0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1], basis="zetaSV")) == "2 * zetaSV(3)^2 * zetaSV(5) + 30 * zetaSV(11)"
    assert (0, (0, 1), (), 1) in [(p, u, v, int(str(c))) for p, u, v, c in sv_expansion_at_zero([0, 1]) if not v]
    assert same(sv_series([0, 1], z), parse("hpl(z, 0, 1) - hpl(conjugate(z), 0, 1) - L*log(1 - conjugate(z))"))
    assert same(sv_diagonal([0, 0, 1, 1], n, convention="G"), 1 / n**4)


def test_koba_nielsen():
    assert same(kn_shift(parse("1"), z, s, t), s**2 / (s + t) ** 2)
    assert same(kn_shift(parse("svhpl(z, 1)"), z, s, t, "1-z"), t**2 / (s + t) ** 2 * parse("svhpl(z, 1)") - 2 * s * t / (s + t) ** 3)
    assert same(kn_crossing(parse("svhpl(z, 0)"), z, s, t, "st"), parse("-svhpl(z, 1)"))  # L_0(1 - z) = -L_1(z)
    assert same(kn_symmetrize(parse("svhpl(z, 0, 1)"), z), parse("(svhpl(z, 0, 1) + svhpl(z, 1, 0))/2"))


def test_nested_sums_and_zeta_reg():
    assert same(hpl_coefficient([0, 1, 1], n), parse("zSum(n - 1, 1)/n^2"))
    assert same(zsum_generating([2, 1], parse("x")), parse("hpl(x, 0, 1, 1)/(1 - x)"))
    assert same(zsum_stuffle(parse("zSum(n, 1)^2")), parse("2*zSum(n, 1, 1) + zSum(n, 2)"))
    assert same(zeta_reg(1, [2], eps), parse("pi^2/(12*eps) + pi^2*EulerGamma/6 - 2*zeta(3)"))
    assert same(zeta_reg(-2, [1, 1], eps), parse("1/(16*eps) + EulerGamma/8 - 17/48"))
    assert canonical_word([1, 1, 0]) == (0, 0, 1) and word_orbit([0, 1]) == [(0, 1), (1, 0)]


@pytest.fixture(scope="module")
def session():
    return Session()


def test_bridge(session):
    def hep(fn, **args):
        r = session.handle({"op": "hep", "fn": fn, "args": args})
        assert r["ok"], r
        return r["output"]
    assert hep("sv_transform", word=[0, 0, 1, 1], z="z", kind="conj") == "SVHPL[{1, 1, 0, 0}, z] - 2*SVHPL[{1}, z]*Zeta[3]"
    assert hep("sv_transform_table", word=[1, 0, 1, 1], kind="conj", convention="G") == "<|{1} -> 6*Zeta[3], {1, 1, 0, 1} -> 1|>"
    assert hep("sv_reduce", expr="SVHPL[{0, 1}, z] SVHPL[{1}, z]", z="z") == "2*SVHPL[{0, 1, 1}, z] + SVHPL[{1, 0, 1}, z]"
    assert hep("sv_single_valued", expr="HPL[{0, 1}, z]", z="z") == "False"
    assert hep("svhpl", word=[0, 1], z="z", convention="G", zbar="zb") == "Log[z]*Log[1 - zb] - HPL[{0, 1}, z] - HPL[{1, 0}, zb]"
    assert hep("sv_n", expr="SVHPL[{0, 0, 1, 1}, 1/3 + I/2]", digits=20).startswith("(-0.67708023678916")
    assert "EulerGamma" in hep("zeta_reg", n=-1, b=[1], eps="eps")
