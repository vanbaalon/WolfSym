"""Result memo of simplify/fullSimplify and the rule head index (W6-8): same results, correct keys and bypasses."""
import wolfsymb as w
from wolfsymb import simprules, simplifyext
from wolfsymb.assumptions import Assumptions, assuming
from wolfsymb.simpsearch import full_simplify

pa = w.parse


def setup_function(_):
    simplifyext.memo_clear()


def test_hit_returns_same_value_and_counts():
    e = pa("sin(x)^2 + cos(x)^2 + y")
    a = w.simplify(e)
    n = simplifyext.memo_size()
    assert n >= 1
    assert w.simplify(e) is a or w.simplify(e) == a
    assert simplifyext.memo_size() == n


def test_key_includes_assumptions():
    e = pa("sqrt(x^2)")
    free = w.simplify(e)
    with assuming("x > 0"):
        pos = w.simplify(e)
    assert pos == pa("x")
    assert free != pos
    assert w.simplify(e) == free                 # back outside the scope: the unassumed result, not the cached positive one
    assert w.simplify(e, assumptions="x > 0") == pos


def test_key_includes_options_and_full():
    e = pa("(x^2 - 1)/(x - 1)")
    assert w.simplify(e) == pa("x + 1")
    assert w.simplify(e, moves=False) == pa("x + 1")
    a = w.simplify(pa("sqrt(a + 2*sqrt(a - 1))"), denest=False)
    b = w.simplify(pa("sqrt(a + 2*sqrt(a - 1))"))
    assert a == w.simplify(pa("sqrt(a + 2*sqrt(a - 1))"), denest=False)
    assert b == w.simplify(pa("sqrt(a + 2*sqrt(a - 1))"))
    assert full_simplify(e) == pa("x + 1")


def test_bypass_report_budget_modulo_propose():
    e = pa("(x^2 - 1)/(x - 1)")
    w.simplify(e, report=True)
    assert simplifyext.memo_size() == 0
    w.simplify(e, budget=w.Budget(seconds=5))
    assert simplifyext.memo_size() == 0
    w.simplify(pa("x^2 + y"), modulo=["x == 1"])
    assert simplifyext.memo_size() == 0
    full_simplify(e, report=True)
    assert simplifyext.memo_size() == 0


def test_bounded_lru():
    old = simplifyext._MEMO_MAX
    simplifyext._MEMO_MAX = 3
    try:
        for k in range(6):
            w.simplify(pa(f"x + {k} + sin(y)^2 + cos(y)^2"))
        assert simplifyext.memo_size() == 3
    finally:
        simplifyext._MEMO_MAX = old


def test_registry_version_in_key():
    from wolfsymb import specialvalues
    v = specialvalues.registry_version()
    e = pa("sin(x)")
    w.simplify(e)
    n = simplifyext.memo_size()
    specialvalues._VERSION[0] += 1
    try:
        w.simplify(e)
        assert simplifyext.memo_size() == n + 1      # a new registry version is a new key
    finally:
        specialvalues._VERSION[0] = v


def test_rule_index_equals_full_rule_list():
    exprs = ["asin(sin(x))", "sqrt(2)*sqrt(4 + sqrt(15))", "tanh(atanh(b) + atanh(c))", "log(exp(x)) + exp(log(y))",
             "sin(x)^2 + cos(x)^2 + exp(a)*exp(b)", "atan(1/2) + atan(1/3)", "cosh(x)^2 - sinh(x)^2", "x^2 + 1"]
    for text in exprs:
        for facts in (Assumptions(), Assumptions("x > 0 && x < 1 && b > 0 && c > 0 && y > 0")):
            simprules.INDEXED = True
            a = simprules.apply_rules(pa(text), facts)
            simprules.INDEXED = False
            try:
                b = simprules.apply_rules(pa(text), facts)
            finally:
                simprules.INDEXED = True
            assert a == b, text
