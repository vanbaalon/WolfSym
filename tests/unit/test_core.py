"""Catalogue section A (PLAN-V4 §8): core language, contexts and budgets."""

from fractions import Fraction

import pytest

import wolfsymb as ws

from wolfsymb import (
    E,
    I,
    Unknown,
    budget,
    canonical,
    context,
    cos,
    equivalent,
    exp,
    expand,
    free_symbols,
    function,
    log,
    parse,
    pi,
    rational,
    replace,
    sin,
    sqrt,
    substitute,
    symbol,
    symbols,
)
from wolfsymb.errors import (
    ArityError,
    AssumptionError,
    ContextMismatchError,
    DeclarationConflictError,
    DivisionByZeroError,
    ExactnessError,
    ExpansionBudgetExceeded,
    ParseError,
    WolfSymbError,
)


# 001 symbol
def test_symbol_identity():
    assert symbol("x") == symbol("x")
    assert symbol("x", positive=True) != symbol("x")
    assert symbol("x", positive=True) == symbol("x", positive=True, real=True)  # implied assumptions
    with pytest.raises(AssumptionError):
        symbol("x", positive=True, negative=True)
    with pytest.raises(DeclarationConflictError):
        symbol("a_b")  # '_' marks an index in FacetIR
    with pytest.raises(DeclarationConflictError):
        symbol("I")


# 002 symbols
def test_symbols_order():
    assert symbols("x y")[1] == symbol("y")
    assert symbols("a, b, c") == (symbol("a"), symbol("b"), symbol("c"))


# 003 rational
def test_rational():
    assert rational(2, 4) == rational(1, 2)
    assert rational(6, 3) == 2
    assert rational(1, 2) == Fraction(1, 2)
    with pytest.raises(ZeroDivisionError):
        rational(1, 0)


# 004 function
def test_function_heads():
    x = symbol("x")
    f = function("f", 1)
    assert f(x) != x
    assert function("f", 1) is f or function("f", 1).name == "f"  # idempotent re-declaration
    with pytest.raises(ArityError):
        f(x, x)
    f2 = function("f", 2)  # name and arity identify a function: f(x) and f(x, y) coexist
    assert f2(x, x) != f(x) and f2(x, x).head.arity == 2
    with pytest.raises(DeclarationConflictError):
        function("sin", 2)


# 005 context
def test_contexts():
    c = context(metric_signature="mostly_minus")
    assert context(metric_signature="mostly_minus") == c
    assert c.conventions == {"metric_signature": "mostly_minus"}
    assert c.characteristic == 0
    x1 = symbol("x")
    x2 = symbol("x", context=c)
    assert x1 != x2
    with pytest.raises(ContextMismatchError):
        x1 + x2


# 006 budget
def test_budget():
    b = budget(terms=10**6)
    assert b.terms == 10**6
    with pytest.raises(Exception):
        b.terms = 1  # immutable


# 007 parse
def test_parse(scalars):
    x = scalars["x"]
    assert parse("x^2+1", symbols={"x": x}) == x**2 + 1
    assert parse("sin(pi * x)") == sin(pi * x)
    with pytest.raises(ParseError):
        parse("__import__('os').system('echo unsafe')")
    with pytest.raises(ExactnessError):
        parse("x + 0.5")
    with pytest.raises(ParseError):
        parse("y + 1", strict=True)


# 009 free_symbols
def test_free_symbols(scalars):
    x, y = scalars["x"], scalars["y"]
    assert free_symbols(x + y) == {x, y}
    assert free_symbols(sin(x) * pi + 3) == {x}


# 010 substitute
def test_substitute(scalars):
    x, y, f = scalars["x"], scalars["y"], scalars["f"]
    assert substitute(x - y, {x: y, y: x}) == y - x
    assert substitute(f(x) + x, {x: y}) == f(y) + y
    assert substitute(x**2, {x: 3}) == 9


# 011 replace
def test_replace(scalars):
    x, y = scalars["x"], scalars["y"]
    assert replace((x + 1) ** 2, x + 1, y) == y**2


# 012 canonical
def test_canonical_idempotent(scalars):
    x, y = scalars["x"], scalars["y"]
    e = (x + 1) ** 2 * sin(y) - rational(3, 4) * x * y + exp(x) * exp(y)
    assert canonical(canonical(e)) == canonical(e) == e


# 013 equivalent
def test_equivalent(scalars):
    x, y = scalars["x"], scalars["y"]
    assert equivalent(x + x, 2 * x) is True
    assert equivalent((x + 1) ** 2, x**2 + 2 * x + 1) is True
    assert equivalent(1 / x + 1 / y, (x + y) / (x * y)) is True
    assert equivalent(x, y) is False
    r = equivalent((x + 1) ** 2, x**2 + 1, evidence=True)
    assert r["value"] is False and r["witness"]
    assert equivalent(sin(x) ** 2 + cos(x) ** 2, 1) is True  # exponential form (wolfsymb.trig)
    assert equivalent(sin(x) * (sin(x) + 1), sin(x) ** 2 + sin(x)) is True


def test_unknown_is_not_falsy():
    with pytest.raises(TypeError):
        bool(Unknown)


# 015 expand
def test_expand(scalars):
    x = scalars["x"]
    assert expand((x + 1) ** 2) == x * x + 2 * x + 1
    with pytest.raises(ExpansionBudgetExceeded) as info:
        expand((x + scalars["y"] + scalars["z"] + 1) ** 30, max_terms=1000)
    assert info.value.partial is not None
    assert info.value.code == "E_BUDGET_EXPANSION"


def test_exactness(scalars):
    x = scalars["x"]
    with pytest.raises(ExactnessError):
        x + 0.5
    with pytest.raises(TypeError):
        x ^ 2
    assert x / 3 == rational(1, 3) * x
    assert x + Fraction(1, 2) == x + rational(1, 2)
    assert (x == 0.5) is False


def test_division_by_zero(scalars):
    with pytest.raises(DivisionByZeroError):
        scalars["x"] / 0
    with pytest.raises(ZeroDivisionError):
        rational(0) ** -1


def test_expression_truth_value_is_ambiguous(scalars):
    with pytest.raises(TypeError):
        bool(scalars["x"] + 1)


def test_l0_rules(scalars):
    x, y = scalars["x"], scalars["y"]
    assert x * x == x**2
    assert x - x == 0
    assert 2 * (x + y) != 2 * x + 2 * y  # products never distribute
    assert x + 2 * (x + y) == 3 * x + 2 * y  # sums flatten numeric multiples of sums
    assert (x**2) ** rational(1, 2) != x
    assert sqrt(8) == 2 * sqrt(2)
    assert sqrt(2) * sqrt(3) == sqrt(6)
    assert exp(x) * exp(-x) == 1
    assert E == exp(1)
    assert exp(log(x)) == x
    assert I * I == -1


def test_errors_have_codes():
    with pytest.raises(WolfSymbError) as info:
        parse("(")
    assert info.value.code == "E_PARSE"


def test_hash_consistent_with_eq(scalars):
    x, y = scalars["x"], scalars["y"]
    a = (x + y) ** 2
    b = (y + x) ** 2
    assert a == b and hash(a) == hash(b)
    assert len({a, b, x}) == 2


# ---------------------------------------------------------------- fixes from the documentation review

def test_pickle_copy_and_import():
    import copy
    import pickle
    c = ws.context(review="1")
    x = ws.symbol("x", context=c)
    e = ws.sin(x) + x**2 / 3
    assert pickle.loads(pickle.dumps(e)) == e and copy.deepcopy(e) == e
    assert (ws.import_(ws.pi, c) * x).context == c


def test_protected_function_names_and_log_exp():
    for n in ("pi", "I", "EulerGamma"):
        with pytest.raises(ws.errors.DeclarationConflictError):
            ws.function(n, 1)
    assert ws.log(ws.E) == 1 and ws.log(ws.exp(ws.rational(3, 2))) == ws.rational(3, 2)
    assert ws.log(ws.exp(ws.I)) != ws.I  # no branch assumption for complex arguments


def test_interrupt_without_deadline():
    import threading
    import time
    x, y, z = ws.symbols("x y z")
    out = {}

    def work():
        try:
            ws.expand((1 + x + y + z) ** 60 * (1 + x - y) ** 40)
            out["r"] = "finished"
        except ws.errors.TimeBudgetExceeded:
            out["r"] = "interrupted"

    t = threading.Thread(target=work)
    t.start()
    time.sleep(0.05)
    ws.interrupt_all()
    t.join()
    assert out["r"] == "interrupted"


def test_derivatives_at_rejects_branch_points():
    x = ws.symbol("x")
    for f in (ws.sqrt(x), ws.log(x)):
        with pytest.raises(ws.errors.UnsupportedDomainError):
            ws.derivatives_at(f, x, 0, 2)


def test_series_side_of_approach():
    x = ws.symbol("x")
    assert ws.series(ws.log(1 - x), x, 1, 2, side=-1).truncate() == ws.log(1 - x)
    assert ws.series((1 - x) ** ws.symbol("a"), x, 1, 0, side=-1).prefactor == (1 - x) ** ws.symbol("a")


def test_equivalent_false_for_constant_differences():
    # reported by the neural-module builder: x + 1 vs x + 2 gave Unknown
    x = ws.symbol("x")
    assert ws.equivalent(x + 1, x + 2) is False
    r = ws.equivalent(ws.sin(x) + 1, ws.sin(x), evidence=True)
    assert r["value"] is False and r["witness"] is not None
    assert ws.equivalent(ws.sqrt(x**2), x) is False  # proved by ball arithmetic at a negative point
    assert ws.equivalent(ws.sin(x) ** 2 + ws.cos(x) ** 2, 1) is True  # trigonometric identity


def test_equivalent_witnesses_respect_assumptions_and_characteristic():
    # audit A3: witnesses must lie in the assumption domain and use arithmetic mod p
    p = ws.symbol("p", positive=True)
    assert ws.equivalent(ws.sqrt(p**2), p) is not False
    xp, yp = ws.symbols("x y", positive=True)
    assert ws.equivalent(ws.log(xp * yp), ws.log(xp) + ws.log(yp)) is not False
    n = ws.symbol("n", negative=True)
    r = ws.equivalent(ws.sqrt(n**2), n, evidence=True)
    assert r["value"] is False and r["witness"]["n"] < 0  # sqrt(n^2) = -n for n < 0
    c = ws.context(characteristic=7)
    y = ws.symbol("y", c)
    assert ws.equivalent(y + 7, y) is True
    r = ws.equivalent(y + 1, y, evidence=True)
    assert r["value"] is False and r["trust"] == "certified"


def test_constant_zero_test():
    # audit A2: constants that together() treats as independent atoms
    x, g = ws.symbols("x g")
    c = ws.log(6) - ws.log(2) - ws.log(3)
    assert ws.limit(x / (c + x), x, 0) == 1
    assert ws.limit(x / (ws.zeta(2) - ws.pi**2 / 6 + x), x, 0) == 1
    assert ws.equivalent(ws.log(6), ws.log(2) + ws.log(3)) is True
    assert ws.equivalent(g * ws.log(6), g * (ws.log(2) + ws.log(3))) is True
    assert ws.equivalent(ws.zeta(3, 1), ws.pi**4 / 360) is True
    assert ws.equivalent(ws.zeta(3), ws.rational(6, 5)) is False
    # related atoms that no rule relates: never an unsound False
    assert ws.equivalent(4 * ws.sqrt(17) / 17, ws.cos(ws.atan(ws.rational(1, 4)))) is ws.Unknown
    assert ws._core.constant_is_zero(ws.cosh(1) - (ws.E + 1 / ws.E) / 2) is None


def test_reserved_variadic_heads_audit_a5():
    for name, arity in [("eta", 1), ("hpl", 2), ("mzv", 3), ("mpl", 1), ("ncmul", 2)]:
        with pytest.raises(ws.errors.DeclarationConflictError):
            ws.function(name, arity)
    x = ws.symbol("x")
    assert ws.parse("eta(x, 2)") == ws.eta(x, 2) and ws.parse("eta(x)") == 1
    e = ws.hpl(x, 0, 1) + ws.eta(x, 2, 1)
    assert ws.deserialize(ws.serialize(e)) == e


def test_interrupt_reaches_parallel_workers():
    # audit A10: worker threads inherit the caller's interrupt scope and deadline
    import threading
    import time
    x, y, z = ws.symbols("x y z")
    big = ws.add(*[(x + k * y + z) ** 40 * (x - y + k) ** 20 for k in range(1, 200)])  # parallel expand path
    out = {}

    def work():
        try:
            ws.expand(big)
            out["r"] = "finished"
        except ws.errors.TimeBudgetExceeded:
            out["r"] = "interrupted"

    t = threading.Thread(target=work)
    t.start()
    time.sleep(0.1)
    ws.interrupt_all()
    t.join()
    assert out["r"] == "interrupted"
