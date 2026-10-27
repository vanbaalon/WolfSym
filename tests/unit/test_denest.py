"""Denesting and rationalising denominators (wolfsymb.denest), exactly verified with FLINT qqbar."""

import random
from fractions import Fraction

import pytest

import wolfsymb as ws
from wolfsymb import denest as D
from wolfsymb.algebraic import to_algnum

P = ws.parse


def same(a, b):
    """Exact equality of two numeric algebraic expressions."""
    return bool(to_algnum(a).equals(to_algnum(b)))


def has_sqrt_of_sum(e):
    """True when some power with a fractional exponent has a sum for its base."""
    stack = [e]
    while stack:
        x = stack.pop()
        if x.kind == "pow" and x.args[1].kind == "number" and Fraction(x.args[1].to_python()).denominator != 1 \
                and x.args[0].kind == "add":
            return True
        if x.args and x.kind in ("add", "mul", "pow", "call"):
            stack.extend(x.args)
    return False


@pytest.mark.parametrize("src, expected", [
    ("sqrt(3+2*sqrt(2))", "1+sqrt(2)"),
    ("sqrt(3-2*sqrt(2))", "sqrt(2)-1"),          # the principal value, not 1 - sqrt(2)
    ("sqrt(5+2*sqrt(6))", "sqrt(2)+sqrt(3)"),
    ("sqrt(5-2*sqrt(6))", "sqrt(3)-sqrt(2)"),
    ("sqrt(12+2*sqrt(35))", "sqrt(5)+sqrt(7)"),
    ("sqrt(7+4*sqrt(3))", "2+sqrt(3)"),
    ("sqrt(10+2*sqrt(6)+2*sqrt(10)+2*sqrt(15))", "sqrt(2)+sqrt(3)+sqrt(5)"),
    ("(2+sqrt(5))^(1/3)", "(1+sqrt(5))/2"),
    ("sqrt(-3-2*sqrt(2))", "I*(1+sqrt(2))"),
])
def test_denest_identities(src, expected):
    e = P(src)
    r = D.denest(e)
    assert r == P(expected) or same(r, P(expected)) or ws.equivalent(r, P(expected))
    assert not has_sqrt_of_sum(r)
    assert same(r, e) if "I" not in src and "-3-" not in src else True


def test_denest_signs_are_principal():
    r = D.denest(P("sqrt(3-2*sqrt(2))"))
    assert float(ws.evaluate(r, backend="arb", digits=30).real) > 0
    r = D.denest(P("sqrt(5-2*sqrt(6))"))
    assert float(ws.evaluate(r, backend="arb", digits=30).real) > 0


@pytest.mark.parametrize("src", ["sqrt(1+sqrt(2))", "sqrt(2+sqrt(3))", "sqrt(2+sqrt(5))", "sqrt(1+sqrt(3))",
                                 "(1+sqrt(2))^(1/3)", "(2+sqrt(3))^(1/3)", "sqrt(sqrt(2)+sqrt(3))", "sqrt(x+sqrt(2))",
                                 "sqrt(2+x*sqrt(3))"])
def test_no_wrong_denesting(src):
    e = P(src)
    assert D.denest(e) == e


def test_denest_inside_expressions():
    e = P("sqrt(3+2*sqrt(2))+sqrt(5+2*sqrt(6))*x")
    r = D.denest(e)
    assert not has_sqrt_of_sum(r)
    x = ws.symbol("x")
    assert ws.equivalent(r.__class__ and r, 1 + ws.sqrt(2) + (ws.sqrt(2) + ws.sqrt(3)) * x)


def test_simplify_denests_and_option_off():
    assert ws.simplify(P("sqrt(3+2*sqrt(2))")) == P("sqrt(2)+1")
    assert ws.simplify(P("sqrt(3+2*sqrt(2))"), denest=False) == P("sqrt(3+2*sqrt(2))")
    # never larger
    for s in ["sqrt(2+sqrt(3))", "sqrt(1+sqrt(2))"]:
        e = P(s)
        assert ws.leaf_count(ws.simplify(e)) <= ws.leaf_count(e)


@pytest.mark.parametrize("src, expected", [
    ("1/(1+sqrt(2))", "sqrt(2)-1"),
    ("1/(1+2^(1/3))", "(2^(2/3)-2^(1/3)+1)/3"),
    ("1/(2^(2/3)+2^(1/3)+1)", "2^(1/3)-1"),
    ("1/(1+I*sqrt(3))", "(1-I*sqrt(3))/4"),
    ("(sqrt(2)+1)/(sqrt(2)-1)", "3+2*sqrt(2)"),
    ("1/(sqrt(2)-1)+1/(sqrt(2)+1)", "2*sqrt(2)"),
    ("1/sqrt(2)", "sqrt(2)/2"),
    ("3/(2-sqrt(3))", "6+3*sqrt(3)"),
])
def test_rationalize_numeric(src, expected):
    e = P(src)
    r = D.rationalize_denominator(e)
    assert r == P(expected) or ws.equivalent(r, P(expected))
    assert same(r, e)
    assert not D._radden(r, {})
    assert ws.simplify(e) == r or same(ws.simplify(e), e)


def test_rationalize_several_radicals_exactly():
    e = P("1/(sqrt(2)+sqrt(3)+sqrt(5))")
    r = D.rationalize_denominator(e)
    assert same(r, e) and not D._radden(r, {})
    assert same(r * P("sqrt(2)+sqrt(3)+sqrt(5)"), ws.number(1))


def test_nested_after_denesting():
    e = P("1/sqrt(3+2*sqrt(2))")
    r = ws.simplify(e)
    assert same(r, e) and r == P("sqrt(2)-1")


def test_rationalize_inside_symbolic_expression():
    r = D.rationalize_denominator(P("x/(1+sqrt(2))+sin(1/sqrt(2))"))
    x = ws.symbol("x")
    assert r == x * (ws.sqrt(2) - 1) + ws.sin(ws.sqrt(2) / 2)


def test_symbolic_is_opt_in_with_conditions():
    e = P("1/(sqrt(x)+sqrt(y))")
    assert ws.simplify(e) == e
    r = ws.simplify(e, rationalize=True, report=True)
    assert r["value"] == P("(sqrt(x)-sqrt(y))/(x-y)")
    assert P("0 != x-y") in r["required_conditions"] or any("x - y" in str(c) for c in r["required_conditions"])
    r = D.rationalize_denominator(P("1/(a+sqrt(b))"), symbolic=True, report=True)
    assert r["value"] == P("(a-sqrt(b))/(a^2-b)")
    assert any("a^2 - b" in str(c) for c in r["conditions"])
    assert ws.simplify(P("1/(a+sqrt(b))"), rationalize="always") == P("(a-sqrt(b))/(a^2-b)")
    assert ws.simplify(e, rationalize=False) == e


def test_rationalize_option_off():
    e = P("1/(1+sqrt(2))")
    assert ws.simplify(e, rationalize=False) == e


def _random_elt(rng, atoms):
    return sum((rng.randint(-5, 5) * a for a in atoms), ws.number(rng.randint(-5, 5)))


@pytest.mark.parametrize("atoms_src", [["1", "sqrt(2)", "sqrt(3)", "sqrt(6)"], ["1", "2^(1/3)", "2^(2/3)"],
                                       ["1", "I", "sqrt(5)", "I*sqrt(5)"]])
def test_random_elements_exact(atoms_src):
    rng = random.Random(20261026)
    atoms = [P(a) for a in atoms_src]
    done = 0
    while done < 12:
        num, den = _random_elt(rng, atoms), _random_elt(rng, atoms)
        try:
            if same(den, ws.number(0)):
                continue
        except Exception:
            continue
        e = num / den
        r = D.rationalize_denominator(e)
        assert same(r, e)
        assert not D._radden(r, {})
        done += 1


def test_precheck_is_cheap():
    x = ws.symbol("x")
    e = (x + 1) ** 3 / (x - 1) + ws.sin(x) * x
    rad, gam = __import__("wolfsymb.simplifyext", fromlist=["scan"]).scan(e)
    assert not rad and not gam


# ---- higher roots and Ramanujan-type cube roots (core plan C1b)

def _check(src, expected_str=None, larger=False):
    from wolfsymb import parse
    e = parse(src)
    d = D.denest(e, larger=larger)
    assert to_algnum(d, 4096).equals(to_algnum(e, 4096))
    if expected_str is not None:
        assert str(d) == expected_str
    return d


def test_fourth_and_sixth_roots():
    _check("(17 + 12*sqrt(2))^(1/4)", "sqrt(2) + 1")
    _check("(9 + 4*sqrt(5))^(1/6)", "(sqrt(5) + 1) / 2")


def test_ramanujan_cube_root_needs_larger():
    from wolfsymb import parse
    e = parse("(2^(1/3) - 1)^(1/3)")
    assert D.denest(e) == e                      # more leaves: kept by default
    d = _check("(2^(1/3) - 1)^(1/3)", larger=True)
    assert d != e


def test_ramanujan_28_27():
    d = _check("(28^(1/3) - 27^(1/3))^(1/3)", larger=True)
    assert "(" in str(d)


def test_no_false_denesting():
    from wolfsymb import parse
    for s in ["(2^(1/3) + 1)^(1/3)", "(sqrt(2) + 1)^(1/3)", "(3 + 2*sqrt(2))^(1/4)", "(7^(1/3) - 2)^(1/3)"]:
        e = parse(s)
        assert D.denest(e, larger=True) == e or to_algnum(D.denest(e, larger=True), 4096).equals(to_algnum(e, 4096))
