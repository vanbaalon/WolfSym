"""Behaviour found wrong while documenting every function (docs/doc-findings.md), now fixed."""

import io

import mpmath
import pytest

import wolfsymb as w
from wolfsymb import _core
from wolfsymb.script import Interpreter, ScriptError, run_text


def run(src: str) -> list[str]:
    out = io.StringIO()
    run_text(src.strip() + "\n", out=out)
    return [line.strip() for line in out.getvalue().splitlines() if not line.lstrip().startswith("»")]


def one(src: str) -> str:
    return run(src)[-1]


# ---------------------------------------------------------------- parsing

@pytest.mark.parametrize("src, core", [
    ("x |-> x > 2", "(lam (binder x _) (> x 2))"),
    ("x |-> x > 0 && x < 1", "(lam (binder x _) (&& (> x 0) (< x 1)))"),
    ("(x |-> x) > 2", "(> (lam (binder x _) x) 2)"),
    ("map(x |-> x + 1, l) // f", "(// (map (lam (binder x _) (+ x 1)) l) f)"),
    ("!a && b", "(&& (not a) b)"),
    ("!a = b", "(not (= a b))"),
    ("a != b", "(!= a b)"),
])
def test_lambda_body_and_prefix_not(src, core):
    assert _core.facet_convert(src, "surface", "core") == core
    back = _core.facet_convert(core, "core", "surface")
    assert _core.facet_convert(back, "surface", "core") == core          # the printer round-trips


def test_lambdas_in_scripts():
    assert one("select({1, 2, 3, 4}, x |-> x > 2)") == "{3, 4}"
    assert one("map(t |-> t^2, {1, 2, 3})") == "{1, 4, 9}"
    assert one("select({1, 2, 3, 4}, x |-> !(x > 2))") == "{1, 2}"
    assert one("cases({f(1), g(2), f(3)}, f(?x) |-> x^2)") == "{1, 9}"


def test_interpreter_run_sets_the_current_interpreter():
    it = Interpreter(io.StringIO())
    it.run("select({1, 2, 3, 4}, x |-> x > 2)\n")
    assert "{3, 4}" in it.out.getvalue()


# ---------------------------------------------------------------- list library

@pytest.mark.parametrize("src, expected", [
    ("range(10, 1, -3)", "{10, 7, 4, 1}"),
    ("arrayFlatten({{{{1, 0}, {0, 1}}, 5}, {0, {{1, 0}, {0, 1}}}})",
     "{{1, 0, 5, 5}, {0, 1, 5, 5}, {0, 0, 1, 0}, {0, 0, 0, 1}}"),
    ("mapAt(g, {{1, 2}, {3, 4}}, {1, 2})", "{{1, g(2)}, {3, 4}}"),
    ("mapAt(g, {a, b, c}, {{1}, {3}})", "{g(a), b, g(c)}"),
    ("thread(f({a, b}, {c, d}))", "{f(a, c), f(b, d)}"),
    ("thread(f({a, b}, c))", "{f(a, c), f(b, c)}"),
    ("thread({a, b} = {c, d})", "{a = c, b = d}"),
    ("position({a, {b, a}, f(a)}, a)", "{{1}, {2, 2}, {3, 1}}"),
    ("freeQ({1, {x}}, x)", "false"),
    ("count({1, x, 2, y}, cond(?n, integerQ(n)))", "2"),
    ("memberQ({x, 1}, cond(?n, integerQ(n)))", "true"),
    ("integerPartitions(0)", "{{}}"),
    ("outer(f, {a, b}, {c}, {d, e})", "{{{f(a, c, d), f(a, c, e)}}, {{f(b, c, d), f(b, c, e)}}}"),
    ("part({a, b, c, d}, span(2, -1))", "{b, c, d}"),
    ("matrix({{1, 2}, {3, 4}})", "{{1, 2}, {3, 4}}"),
])
def test_list_library(src, expected):
    assert one(src) == expected


@pytest.mark.parametrize("src, message", [
    ("first({})", "the list is empty"),
    ("mapAt(g, {a, b}, 5)", "out of range"),
    ("part({a, b}, 5)", "index 5 out of range"),
])
def test_list_errors_name_the_problem(src, message):
    with pytest.raises(ScriptError, match=message):
        run(src)


# ---------------------------------------------------------------- numbers

@pytest.mark.parametrize("src, expected", [
    ("pochhammer(x, -2)", "1 / ((x - 2) * (x - 1))"),
    ("binomial(-3, 2)", "6"),
    ("binomial(1/2, 2)", "-1/8"),
    ("binomial(-3, -5)", "6"),
    ("binomial(n, k)", "binomial(n, k)"),
    ("factorial(1/2)", "sqrt(pi) / 2"),
    ("mod(7/2, 2)", "3/2"),
    ("gcd(1/2, 1/3)", "1/6"),
    ("mod(x, 2)", "mod(x, 2)"),
    ("evenQ(1/2)", "false"),
    ("chop({N(10^-11), N(3/2)})", "{0, 1.5000000000000000000}"),
    ("rationalize(N(1/2))", "1/2"),
    ("rationalize(N(pi), 1/100)", "22/7"),
    ("rationalize(N(pi))", "3.1415926535897932385"),
])
def test_number_functions(src, expected):
    assert one(src) == expected


@pytest.mark.parametrize("src, expected", [
    ("matrixExp({{0, 1}, {-1, 0}})", "{{cos(1), sin(1)}, {-sin(1), cos(1)}}"),
    ("matrixExp({{1, 1}, {0, 1}})", "{{exp(1), exp(1)}, {0, exp(1)}}"),
    ("matrixExp({{1, -2}, {1, 3}})",
     "{{exp(2) * (cos(1) - sin(1)), -2 * exp(2) * sin(1)}, {exp(2) * sin(1), exp(2) * (cos(1) + sin(1))}}"),
])
def test_matrix_exp(src, expected):
    assert one(src) == expected


def test_metric_as_a_matrix():
    out = run("g := metric({{1, 0}, {0, r^2}}, {t, r})\ninverse(g)\nmetricTensor(g)")
    assert out[-2:] == ["{{1, 0}, {0, 1 / r^2}}", "{{1, 0}, {0, r^2}}"]


def test_exp_to_trig_with_constant_phases():
    I, x = w.I, w.symbol("x")
    assert str(w.exp_to_trig((w.exp(-I) + w.exp(I)) / 2)) == "cos(1)"
    assert str(w.exp_to_trig(w.exp(2 - I) + w.exp(2 + I))) == "2 * cos(1) * exp(2)"
    assert str(w.exp_to_trig(w.exp((1 + I) * x))) == "cos(x) * exp(x) + I * exp(x) * sin(x)"


# ---------------------------------------------------------------- sums and products

SUMS = [
    ("sum[k : 1 .. inf](1/k^2)", "pi^2 / 6", lambda k: 1 / k**2, 1),
    ("sum[k : 1 .. inf](1/k^3)", "zeta(3)", lambda k: 1 / k**3, 1),
    ("sum[k : 1 .. inf](1/(4 k^2 - 1))", "1/2", lambda k: 1 / (4 * k**2 - 1), 1),
    ("sum[k : 0 .. inf]((-1)^k/(2 k + 1))", "pi / 4", lambda k: (-1)**k / (2 * k + 1), 0),
    ("sum[k : 1 .. inf]((-1)^(k + 1)/k)", "log(2)", lambda k: (-1)**(k + 1) / k, 1),
    ("sum[k : 0 .. inf](1/((3 k + 1) (3 k + 2)))", "sqrt(3) * pi / 9", lambda k: 1 / ((3 * k + 1) * (3 * k + 2)), 0),
    ("sum[k : 0 .. inf](k^2/3^k)", "3/2", lambda k: k**2 / mpmath.mpf(3)**k, 0),
]


@pytest.mark.parametrize("src, expected, term, start", SUMS)
def test_infinite_sums(src, expected, term, start):
    assert one(src) == expected
    value = w.evaluate(w.parse(expected), backend="arb", digits=20)
    assert abs(float(value) - float(mpmath.nsum(term, [start, mpmath.inf]))) < 1e-12


@pytest.mark.parametrize("src, expected", [
    ("sum[k : 1 .. n](1/(k (k + 1)))", "n / (n + 1)"),
    ("sum[k : 1 .. n](k^2)", "n^3 / 3 + n^2 / 2 + n / 6"),
    ("sum[k : 0 .. n](x^k)", "(x^(n + 1) - 1) / (x - 1)"),
    ("sum[k : 1 .. n](k 2^k)", "2^(n + 1) * n - 2^(n + 1) + 2"),
    ("product[k : 1 .. n](k)", "factorial(n)"),
    ("product[k : 1 .. n]((k + 1)/k)", "n + 1"),
    ("product[k : 1 .. n](k + 1/2)", "pochhammer(3/2, n)"),
    ("product[k : 1 .. n](2 k)", "2^n * factorial(n)"),
])
def test_symbolic_bounds(src, expected):
    assert one(src) == expected


@pytest.mark.parametrize("src, message", [
    ("sum[k : 1 .. inf](1/k)", "diverges"),
    ("sum[k : 0 .. inf](2^k)", "diverges"),
    ("sum[k : 0 .. inf](1/k^2)", "pole at k = 0"),
    ("sum[k : 1 .. inf](1/(k^3 + 2))", "linear factors"),   # 1/(k^2 + 1) has a closed form since W7-1 (pi a coth(pi a))
])
def test_sums_without_closed_form_say_why(src, message):
    with pytest.raises(ScriptError, match=message):
        run(src)


# ---------------------------------------------------------------- assumptions

def test_assume_follows_the_parameter():
    out = run("R(r) := simplify(sqrt(r^2)) @ assume(r > 0)\nR(q)\nR(-3)\n"
              "simplify(sqrt(a^2 b^2)) @ assume(a > 0, b < 0)\nsqrt(s^2)")
    assert out == ["q", "3", "-a * b", "sqrt(s^2)"]


def test_assume_statement_conditions():
    assert one("assume(m < 0)\nsimplify(sqrt(m^2))") == "-m"
    with pytest.raises(ScriptError, match="assume takes"):
        run("assume(m > 1)")


# ---------------------------------------------------------------- options

def test_node_budget_and_rejected_options():
    x, y = w.symbols("x y")
    with pytest.raises(w.errors.NodeBudgetExceeded) as info:
        w.expand((x + y)**10, budget=w.Budget(nodes=5))
    assert info.value.code == "E_BUDGET_NODES" and info.value.partial is not None
    assert w.expand((x + y)**2, budget=w.Budget(nodes=50)) == x**2 + 2*x*y + y**2
    with pytest.raises(w.errors.UnsupportedDomainError):
        w.equivalent(x, y, method="numeric")
    with pytest.raises(w.errors.UnsupportedDomainError):
        w.deserialize(w.serialize(x), validate=False)
