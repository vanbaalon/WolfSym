"""Canonical products of radicals (kernel) and power/log merging (wolfsymb.powsimp), core plan C3."""
import math
import random

import pytest

import wolfsymb as w
from wolfsymb import api
from wolfsymb.assumptions import Assumptions
from wolfsymb.powsimp import powsimp

R = w.run


def val(e, **pt):
    b = api.evaluate(e, {api.symbol(k): api.number(v) for k, v in pt.items()}, backend="arb", digits=30)
    return complex(b._re, b._im)


# Mathematica (15.0.1) results; the kernel keeps its own prime-split form for quotients (sqrt(6)/3 for Sqrt[2/3]).
MATH_CASES = [
    ("sqrt(2)*sqrt(3)", "sqrt(6)"),
    ("sqrt(2)*sqrt(3)*sqrt(5)", "sqrt(30)"),
    ("2^(1/3)*3^(1/3)", "6^(1/3)"),
    ("2^(1/3)*5^(1/3)*7^(1/3)", "70^(1/3)"),
    ("sqrt(6)*sqrt(10)", "2*sqrt(15)"),
    ("sqrt(2)*sqrt(8)", "4"),
    ("sqrt(12)*sqrt(3)", "6"),
    ("sqrt(2)*sqrt(3)*sqrt(6)", "6"),
    ("2^(1/2)*3^(1/3)", "sqrt(2)*3^(1/3)"),
    ("2^(1/3)*3^(2/3)", "2^(1/3)*3^(2/3)"),
    ("2^(1/3)*2^(1/2)", "2^(5/6)"),
    ("sqrt(2)*2^(1/3)*3^(1/3)", "2^(5/6)*3^(1/3)"),
    ("2^(1/3)*6^(1/3)", "2^(2/3)*3^(1/3)"),
    ("sqrt(2)*sqrt(3)*x", "sqrt(6)*x"),
    ("sqrt(2)*sqrt(3)*sqrt(x)", "sqrt(6)*sqrt(x)"),
    ("2^(1/3)*3^(1/3)*x^(1/3)", "6^(1/3)*x^(1/3)"),
    ("sqrt(2)*sqrt(-3)", "I*sqrt(6)"),
    ("sqrt(-2)*sqrt(-3)", "-sqrt(6)"),
    ("sqrt(-2)*sqrt(3)", "I*sqrt(6)"),
    ("I*sqrt(2)*sqrt(3)", "I*sqrt(6)"),
    ("(sqrt(2))^3*(sqrt(3))^3", "6*sqrt(6)"),
    ("2^(1/4)*3^(1/4)", "6^(1/4)"),
    ("sqrt(2)*sqrt(3)^3", "3*sqrt(6)"),
]


@pytest.mark.parametrize("src,want", MATH_CASES)
def test_evaluation_time_merge(src, want):
    assert R(src) == R(want)


def test_printed_forms():
    assert str(R("sqrt(2)*sqrt(3)*sqrt(5)")) == "sqrt(30)"
    assert str(R("2^(1/3)*3^(1/3)")) == "6^(1/3)"
    assert str(R("sqrt(2)/sqrt(3)")) == "sqrt(6) / 3"
    assert str(R("sqrt(2)/sqrt(6)")) == "sqrt(3) / 3"
    assert str(R("sqrt(8)")) == "2 * sqrt(2)"


def test_negative_bases_keep_the_branch():
    # (-2)^(1/3) 3^(1/3) = (-1)^(1/3) 6^(1/3), (-2)^(1/3) (-3)^(1/3) = (-1)^(2/3) 6^(1/3): principal branches
    for a, b, q in [(-2, 3, 3), (-2, -3, 3), (-5, 7, 5), (2, -3, 4), (-2, -3, 4)]:
        e = R(f"({a})^(1/{q})*({b})^(1/{q})")
        want = complex(a) ** (1 / q) * complex(b) ** (1 / q)
        assert abs(val(e) - want) < 1e-12


def test_numeric_merge_matches_floats():
    rng = random.Random(7)
    for _ in range(40):
        q = rng.choice([2, 3, 4, 5])
        ps = [rng.choice([2, 3, 5, 6, 7, 10, 12, 18, 30]) for _ in range(rng.randint(2, 4))]
        e = R("*".join(f"{p}^(1/{q})" for p in ps))
        want = math.prod(p ** (1 / q) for p in ps)
        assert abs(val(e) - want) < 1e-12 * max(1.0, want)


def test_powsimp_fibonacci_base():
    e = R("(1/2)^n*(1+sqrt(5))^n")
    m = powsimp(e)
    assert m.kind == "pow" and m.args[0].kind in ("add", "mul")  # the kernel keeps ((1+sqrt(5))/2)^n whole (Mathematica)
    assert e == m
    assert api.simplify(e) == m
    for n in (1, 2, 3, 7, 10):
        assert abs(val(m, n=n) - val(e, n=n)) < 1e-12 * abs(val(e, n=n))
    # fractional exponent too
    assert abs(val(m, n=R("1/3")) - val(e, n=R("1/3"))) < 1e-12


def test_powsimp_one_arbitrary_base_is_allowed():
    e = R("(1/2)^n*(1-sqrt(5))^n")           # 1 - sqrt(5) < 0, 1/2 > 0
    m = powsimp(e)
    assert m.kind == "pow"
    for n in (R("1/2"), R("1/3"), 2, 5):
        assert abs(val(m, n=n) - val(e, n=n)) < 1e-12
    # two non-positive bases are not merged
    e2 = R("(1-sqrt(5))^n*(-3)^n")
    assert powsimp(e2) == e2


def test_powsimp_assumptions():
    x, y = R("x"), R("y")
    e = R("sqrt(x)*sqrt(y)")
    assert powsimp(e) == e
    f = Assumptions(api.gt(x, 0), api.gt(y, 0))
    m = powsimp(e, f)
    assert str(m) == "sqrt(x * y)"
    assert str(api.simplify(e, assumptions=["x>0", "y>0"])) == "sqrt(x * y)"
    assert api.simplify(e) == e
    assert str(powsimp(R("x^n*y^n"), f)) == "(x * y)^n"
    # numerics at positive points
    rng = random.Random(3)
    for _ in range(10):
        xv, yv, nv = rng.uniform(0.1, 5), rng.uniform(0.1, 5), rng.uniform(-3, 3)
        a, b = R("x^n*y^n"), powsimp(R("x^n*y^n"), f)
        assert abs(val(a, x=Fraction_(xv), y=Fraction_(yv), n=Fraction_(nv)) -
                   val(b, x=Fraction_(xv), y=Fraction_(yv), n=Fraction_(nv))) < 1e-10


def Fraction_(v):
    from fractions import Fraction
    q = Fraction(v).limit_denominator(1000)
    return R(f"{q.numerator}/{q.denominator}")


def test_logs_of_rationals():
    assert powsimp(R("log(2)+log(3)-log(6)")) == R("0")
    assert str(powsimp(R("log(6)-log(2)"))) == "log(3)"
    assert str(powsimp(R("log(2)+log(3)"))) == "log(6)"
    assert str(powsimp(R("2*log(2)+log(3)"))) == "log(12)"
    assert api.simplify(R("log(2)+log(3)-log(6)")) == R("0")
    assert powsimp(R("log(8)-3*log(2)")) == R("0")
    assert powsimp(R("log(10)-log(2)-log(5)")) == R("0")
    # random linear combinations: value preserved
    rng = random.Random(11)
    for _ in range(25):
        terms = [(rng.randint(-3, 3), rng.choice([2, 3, 5, 6, 10, 12, 15, 30, 7])) for _ in range(rng.randint(2, 5))]
        src = " + ".join(f"({c})*log({q})" for c, q in terms)
        e = R(src)
        want = sum(c * math.log(q) for c, q in terms)
        got = powsimp(e)
        assert abs(val(got) - want) < 1e-12
        assert api.leaf_count(got) <= api.leaf_count(e)


def test_logs_symbolic_positive():
    x, y = R("x"), R("y")
    f = Assumptions(api.gt(x, 0), api.gt(y, 0))
    assert str(powsimp(R("log(x)+log(y)"), f)) == "log(x * y)"
    assert powsimp(R("log(x)+log(y)")) == R("log(x)+log(y)")      # no assumptions: untouched
    m = powsimp(R("log(x)-log(y)"), f)
    assert str(m) == "log(x / y)"


def test_never_bigger():
    for s in ["x^n*y^n", "(1+sqrt(2))^n*(3+sqrt(5))^n + 1", "a^b*c^b", "sqrt(2)*sqrt(x)", "log(x)+log(y)+z"]:
        e = R(s)
        assert api.leaf_count(powsimp(e)) <= api.leaf_count(e)


def test_option_switches_off():
    e = R("(1/2)^n*(1+sqrt(5))^n")
    assert api.simplify(e, powsimp=False) == e
    assert api.simplify(R("log(2)+log(3)"), powsimp=False) == R("log(2)+log(3)")


def test_rsolve_fibonacci_prints_merged():
    f = api.function("f", 1)
    n = R("n")
    r = w.rsolve([f(n + 2) - f(n + 1) - f(n), f(0) - 0, f(1) - 1], f, n)
    s = str(r)
    assert "((sqrt(5) + 1) / 2)^n" in s and "(1/2)^n" not in s and "2^(-n)" not in s
    for k in range(0, 12):
        fib = round(val(api.substitute(r, {n: api.number(k)})).real)
        assert fib == [0, 1, 1, 2, 3, 5, 8, 13, 21, 34, 55, 89][k]


def test_script_function():
    import io
    from wolfsymb.script import run_text
    out = io.StringIO()
    run_text("powerSimplify(log(2) + log(3))", out=out)
    assert "log(6)" in out.getvalue()


def test_corpus_gaps():
    S = lambda s, a=None: api.simplify(R(s), assumptions=a)
    assert S("sqrt(2+sqrt(2))*sqrt(2-sqrt(2))") == R("sqrt(2)")
    assert S("sqrt((1+b)/(1-b))*sqrt((1-b)/(1+b))", ["b>0", "b<1"]) == R("1")
    assert S("g*sqrt(1-1/g^2)", ["g>1"]) == R("sqrt(g^2-1)")
    assert str(S("sqrt(x^2*y^2)", ["element(x,Reals)", "element(y,Reals)"])) == "abs(x) * abs(y)"
    assert S("log(x)/log(2)+log(x)/log(4)-3*(log(x)/(2*log(2)))", ["x>0"]) == R("0")
    # numeric rationalisation is kept only when it does not grow
    assert str(S("1/(1+sqrt(2))")) == "sqrt(2) - 1"
    assert str(S("1/(2^(1/3)+1)")) == "1 / (2^(1/3) + 1)"


def test_corpus_gap_numerics():
    rng = random.Random(5)
    for _ in range(8):
        g = Fraction_(rng.uniform(1.2, 5))
        e = R("g*sqrt(1-1/g^2)")
        m = api.simplify(e, assumptions=["g>1"])
        assert abs(val(e, g=g) - val(m, g=g)) < 1e-12
        x, y = Fraction_(rng.uniform(-5, 5)), Fraction_(rng.uniform(-5, 5))
        e = R("sqrt(x^2*y^2)")
        m = api.simplify(e, assumptions=["element(x,Reals)", "element(y,Reals)"])
        assert abs(val(e, x=x, y=y) - val(m, x=x, y=y)) < 1e-12


def test_log_merge_bounded():
    """Integer multiples of log(p) are merged into log(p^c) only below 65536 bits (f11_1231: 2^31 log 2 became the
    256 MB integer 2^(2^31), > 1.5 GB); small merges are kept."""
    big = R("2147483648*log(2) + x")
    assert powsimp(big) == big
    assert str(powsimp(R("2^20*log(2) + 3*log(3) + 5*log(5)"))) != ""
    assert str(powsimp(R("20*log(2) + 3*log(3)"))) == str(R("log(2^20*27)"))
    e = R("(((-1/2 + pi^2/4)^2)^8 + log(sqrt(2)))")
    r = api.full_simplify(e) if hasattr(api, "full_simplify") else w.full_simplify(e)
    d = val(r) - val(e)
    assert abs(d) < 1e-20
