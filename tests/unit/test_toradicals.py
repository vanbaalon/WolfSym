"""toRadicals (core plan C1b): every result is checked against the indexed root with exact qqbar equality."""
import pytest
from fractions import Fraction

from wolfsymb import api, parse, symbol
from wolfsymb.algebraic import root, to_algnum, is_root
from wolfsymb.toradicals import to_radicals, zeta_expr, is_solvable_quintic

x = symbol("x")


def same(cs, k, maxleaves=None):
    r = root(cs, k)
    e = to_radicals(r)
    assert not is_root(e) or api.leaf_count(e) == 1, (cs, k, e)
    assert to_algnum(e, 20000).equals(to_algnum(r))
    if maxleaves is not None:
        assert api.leaf_count(e) <= maxleaves
    return e


@pytest.mark.parametrize("k", [1, 2, 3])
def test_pure_cubic(k):
    same([-2, 0, 0, 1], k, 20)


@pytest.mark.parametrize("cs", [[1, 1, 0, 1], [1, -3, 0, 1], [-1, -3, 0, 1], [1, -6, 0, 1]])
def test_cubics_all_roots(cs):
    for k in (1, 2, 3):
        same(cs, k)


def test_one_real_root_cubic_has_real_cube_roots():
    e = to_radicals(root([1, 1, 0, 1], 1))
    assert "I" not in str(e)


@pytest.mark.parametrize("cs", [[2, -4, 0, 0, 1], [1, 1, 0, 0, 1], [-2, 0, 0, 0, 1], [1, 0, 0, 0, 1], [-1, -3, 0, 0, 1]])
def test_quartics_all_roots(cs):
    for k in range(1, 5):
        same(cs, k)


def test_binomial_and_unity():
    assert str(same([-2, 0, 0, 0, 0, 0, 1], 1)) == "-2^(1/6)"
    for k in range(1, 5):
        same([1, 1, 1, 1, 1], k, 12)


@pytest.mark.parametrize("n", [7, 9, 13, 17])
def test_cos_two_pi_over_n(n):
    from wolfsymb.toradicals import _zeta_true, _expr
    z = _zeta_true(n)
    a = z.add(z.inv(), 4096)
    e = _expr(a, 10 ** 7)
    assert e is not None
    assert to_algnum(e, 20000).equals(a)


def test_zeta_primes():
    from wolfsymb.toradicals import _zeta_true
    for p in (5, 7, 13):
        assert to_algnum(zeta_expr(p), 20000).equals(_zeta_true(p))


def test_quintic_stays_root():
    r = root(x ** 5 - x + 1, 1)
    assert to_radicals(r) == r


def test_inside_expression():
    r = root([-2, 0, 0, 1], 1)
    assert str(to_radicals(1 + r * x)) in ("2^(1/3) * x + 1", "x * 2^(1/3) + 1", "1 + 2^(1/3) * x")


def test_script():
    import io
    from wolfsymb.script import run_text
    buf = io.StringIO()
    run_text("print(toRadicals(root(x^3 - 2, 1)))", out=buf, echo=False)
    assert "2^(1/3)" in buf.getvalue()


def test_solvable_quintic_decision():
    assert is_solvable_quintic([1, -1, 0, 0, 0, 1]) is False      # x^5 - x + 1
    assert is_solvable_quintic([-2, 0, 0, 0, 0, 1]) is True       # x^5 - 2
    assert is_solvable_quintic([-3, 0, 0, 0, 0, 1]) is True


# ------------------------------------------------------------------------------------------------ wave 6 (C1b)

import time

import mpmath

from wolfsymb import toradicals as T


def _value_ok(e, r, digits=40):
    """e agrees with the root r to `digits` digits, in mpmath and in certified ball arithmetic."""
    a = to_algnum(r)
    en = a.enclosure(4 * digits + 40)
    with mpmath.workdps(digits + 10):
        target = mpmath.mpc(mpmath.mpf(en[0]), mpmath.mpf(en[1]))
        assert abs(T._num(e, digits + 10) - target) < mpmath.mpf(10) ** -digits * (1 + abs(target))
    b = api.evaluate(e, backend="arb", digits=20)
    assert b.certified
    assert abs(complex(float(b.real), float(b.imag)) - complex(en[2], en[3])) < 1e-12 * (1 + abs(complex(en[2], en[3])))


@pytest.mark.parametrize("poly", ["x^5 - 5*x + 12", "x^5 + 20*x + 32", "x^5 + 15*x + 12", "x^5 + 330*x - 4170",
                                  "x^5 - 110*x^3 - 55*x^2 + 2310*x + 979", "16*x^5 + 15*x + 6", "2*x^5 + 3"])
def test_solvable_quintics_all_roots(poly):
    """C5, D5 and F20 quintics: every root in radicals, each matched to its own Root index (Dummit 1991)."""
    p = parse(poly)
    for k in range(1, 6):
        r = root(p, k)
        e = to_radicals(r)
        assert not is_root(e), (poly, k)
        _value_ok(e, r)


def test_quintic_classical_form():
    e = to_radicals(root(parse("x^5 + 15*x + 12"), 1))
    assert api.leaf_count(e) <= 70
    assert "(1800 * sqrt(10) + 5625)^(1/5)" in str(e)


def test_quintic_certificate_rejects_unsolvable():
    for poly in ("x^5 - x + 1", "x^5 + 20*x + 16"):        # S5, A5
        r = root(parse(poly), 1)
        assert to_radicals(r) == r


@pytest.mark.parametrize("p", [11, 13, 17, 19, 23, 29, 31])
def test_two_cos_power_form(p):
    """2 cos(2 pi/p) for every prime up to 31 (Mathematica 15 keeps these as Root objects)."""
    z = T._zeta_true(p)
    a = z.add(z.inv(), 4096)
    r = root([int(c) for c in a.minimal_polynomial()], a.index())
    e = to_radicals(r)
    assert api.leaf_count(e) == 11 and not is_root(e)
    _value_ok(e, r)
    if p <= 13:
        assert to_algnum(e, 4096).equals(a)


@pytest.mark.parametrize("p", [11, 13, 17, 19, 23, 29, 31])
def test_two_cos_nested_radicals(p):
    """unity="radicals": nested radicals of rationals (Gauss periods in the real subfield), under a second."""
    z = T._zeta_true(p)
    a = z.add(z.inv(), 4096)
    r = root([int(c) for c in a.minimal_polynomial()], a.index())
    T._cache.clear()
    t = time.perf_counter()
    e = to_radicals(r, unity="radicals")
    assert time.perf_counter() - t < 3.0                 # about 0.5 s for p = 23 on an idle machine
    assert not is_root(e) and "(-1)^" not in str(e)
    assert T.dag_size(e) <= 4000
    _value_ok(e, r)


@pytest.mark.parametrize("p", [5, 7, 11, 13, 17, 19, 23, 29, 31])
def test_zeta_nested(p):
    T._cache.clear()
    t = time.perf_counter()
    z = zeta_expr(p)
    assert time.perf_counter() - t < 3.0
    assert z is not None and "(-1)^" not in str(z)
    with mpmath.workdps(50):
        assert abs(T._num(z, 50) - mpmath.expjpi(mpmath.mpf(2) / p)) < mpmath.mpf(10) ** -40
    if p <= 13:
        assert to_algnum(z, 20000).equals(T._zeta_true(p))


def test_zeta_sizes_improved():
    """Leaf counts of the nested zeta_p (wave 5: 653, 313, 196, 2030, 155194, 23233, 5301)."""
    sizes = {11: 700, 13: 260, 17: 230, 19: 700, 23: 20000, 29: 6500, 31: 3500}
    for p, bound in sizes.items():
        assert api.leaf_count(zeta_expr(p)) <= bound


def test_gauss_data_identities():
    """Jacobi-sum identities used by the nested radicals hold exactly (checked inside _gauss_data)."""
    for p, d in ((7, 6), (13, 12), (31, 15), (29, 28)):
        G = T._gauss_data(p, d)
        assert G is not None
        for k in range(2, d):
            jk = G["Jk"][k]
            assert T._cf_canon(T._cf_mul(jk, T._cf_conj(jk, d), d), d) == ((0, p ** (k - 1)),)


def test_cyclotomic_element_modes_agree():
    x = {1: 2, 3: -1, 5: Fraction(1, 2)}
    e1 = T.cyclotomic_element_expr(13, x, "power")
    e2 = T.cyclotomic_element_expr(13, x, "radicals")
    assert to_algnum(e1, 4096).equals(to_algnum(e2, 20000))
    assert "(-1)^" in str(e1) and "(-1)^" not in str(e2)


def test_power_form_is_sparse():
    e = T.cyclotomic_element_expr(23, {1: 1, 22: 1}, "power")
    assert api.leaf_count(e) == 11 and str(e).count("(-1)^(2/23)") == 2


def test_budget_counts_dag_nodes():
    z = T._zeta_true(23)
    a = z.add(z.inv(), 4096)
    r = root([int(c) for c in a.minimal_polynomial()], a.index())
    assert is_root(to_radicals(r, budget=100, unity="radicals"))
    e = to_radicals(r, budget=4000, unity="radicals")
    assert not is_root(e) and api.leaf_count(e) > 4000 >= T.dag_size(e)


def test_unity_option_validated():
    from wolfsymb.errors import UnsupportedDomainError
    with pytest.raises(UnsupportedDomainError):
        to_radicals(root([-2, 0, 0, 1], 1), unity="exp")


def test_roots_of_unity_modes():
    r = root([1, 1, 1, 1, 1], 2)
    assert "(-1)^" in str(to_radicals(r))
    e = to_radicals(r, unity="radicals")
    assert "(-1)^" not in str(e) and to_algnum(e, 64).equals(to_algnum(r))


@pytest.mark.parametrize("poly,k", [("x^4 + 5*x^2 + 5", 1), ("x^4 + 5*x^2 + 5", 4), ("x^6 + 6*x^4 + 9*x^2 + 1", 1),
                                    ("x^4 + 8*x + 12", 1), ("x^4 + 8*x + 12", 3), ("x^4 - x - 1", 2)])
def test_no_radicand_on_the_branch_cut(poly, k):
    """A square root of an exactly negative number is written I sqrt(-A): the result evaluates in ball arithmetic."""
    r = root(parse(poly), k)
    e = to_radicals(r)
    assert to_algnum(e, 4096).equals(to_algnum(r))
    _value_ok(e, r)


@pytest.mark.parametrize("poly,k,expected", [("x^4 - 10*x^2 + 1", 2, "sqrt(2) - sqrt(3)"),
                                             ("x^4 - 4*x^2 + 2", 4, "sqrt(sqrt(2) + 2)")])
def test_quartic_denested(poly, k, expected):
    assert str(to_radicals(root(parse(poly), k))) == expected


def test_abelian_quartic_needs_square_roots_only():
    """The resolvent cubic has a rational root: no cube roots in a quintic's D5 resolvent data."""
    for poly in ("x^5 - 5*x + 12", "x^5 + 20*x + 32", "x^5 + 11*x + 44"):   # large resolvent coefficients too
        e = to_radicals(root(parse(poly), 1))
        assert "1/3" not in str(e) and api.leaf_count(e) <= 160, poly


def test_script_options():
    import io
    from wolfsymb.script import run_text
    buf = io.StringIO()
    run_text('print(toRadicals(root(x^4 + x^3 + x^2 + x + 1, 1), unity -> "radicals", budget -> 500))', out=buf,
             echo=False)
    assert "sqrt(5)" in buf.getvalue() and "(-1)^" not in buf.getvalue()


def test_dag_size():
    e = parse("sqrt(2) + sqrt(2)^3 + 1")
    assert T.dag_size(e) < api.leaf_count(e) + 2


def test_mp_precision_restored():
    before = mpmath.mp.prec
    to_radicals(root(parse("x^5 + 15*x + 12"), 2), unity="radicals")
    zeta_expr(13)
    T._cache.clear()
    T.cyclotomic_element_expr(19, {1: 1, 18: 1}, "radicals")
    T.zeta_power_expr(11, 3)
    assert mpmath.mp.prec == before


# ------------------------------------------------------------------------------------------------ subfield towers

def _close(e, r, digits=40):
    import mpmath
    from wolfsymb.toradicals import _num_cut
    a = to_algnum(r)
    with mpmath.workdps(digits + 20):
        en = a.enclosure(int(3.4 * (digits + 30)))
        target = mpmath.mpc(mpmath.mpf(en[0]), mpmath.mpf(en[1]))
        return abs(_num_cut(e, digits + 20) - target) < mpmath.mpf(10) ** (-digits)


TOWERS = [
    ([1, -4, -9, -6, -2, 0, 1], "6T7"),                       # beta + sqrt(beta), beta^3 = beta + 1
    ([-1, -10, 13, -2, -8, 0, 1], "6T3"),                     # sqrt(2) + root of x^3 - x - 1
    ([1, 0, -2, -2, 0, 0, 1], "6T13"),                        # a cubic over Q(sqrt(2))
    ([17, 54, 42, -10, -15, 0, 1], "6T6"),
    ([1, -6, -20, -22, -11, -2, 0, 0, 1], "8T44"),
    ([1, 2, 1, 0, -4, -2, 0, 0, 1], "8T47"),                  # a quartic over Q(sqrt(2)): Ferrari over the subfield
    ([1, -2, -2, -2, 3, -2, 2, 0, 1], "8T47"),
    ([19, 52, 67, 50, 6, -20, -8, 2, 1], "8T35"),
]


@pytest.mark.parametrize("cs,group", TOWERS)
def test_subfield_tower(cs, group):
    from wolfsymb.galois import galois_group
    g = galois_group(cs)
    assert f"{g.degree}T{g.index}" == group and g.solvable
    for k in (1, len(cs) - 1):
        r = root(cs, k)
        e = to_radicals(r)
        assert not is_root(e), (cs, k)
        assert "root" not in str(e)
        assert _close(e, r)


def test_subfield_tower_exact_small():
    """A small tower checked with qqbar (exact)."""
    same([1, 0, -2, -2, 0, 0, 1], 1)


def test_tower_beats_decomposition():
    e = to_radicals(root([576, 0, -960, 0, 352, 0, -40, 0, 1], 1))
    assert api.leaf_count(e) <= 22
    assert to_algnum(e).equals(to_algnum(root([576, 0, -960, 0, 352, 0, -40, 0, 1], 1)))


def test_tower_nonic():
    # cbrt(2) + root of x^3 - 3 x + 1: S3 x C3 of degree 9
    from wolfsymb.algebraic import AlgNum
    a = AlgNum.root(["-2", "0", "0", "1"], 1).add(AlgNum.root(["1", "-3", "0", "1"], 1))
    cs = [int(c) for c in a.minimal_polynomial()]
    r = root(cs, 1)
    e = to_radicals(r)
    assert not is_root(e) and _close(e, r)


def test_unsolvable_sextic_stays_root():
    r = root([1, 1, 0, 0, 0, 0, 1], 1)
    assert is_root(to_radicals(r))
