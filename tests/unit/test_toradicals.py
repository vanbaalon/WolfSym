"""toRadicals (core plan C1b): every result is checked against the indexed root with exact qqbar equality."""
import pytest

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
