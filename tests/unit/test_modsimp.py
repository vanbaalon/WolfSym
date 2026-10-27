import pytest

from wolfsymb import api, parse
from wolfsymb.modsimp import simplify_modulo, normal_form


def sm(t, eqs, **kw):
    return simplify_modulo(parse(t), eqs, **kw)


def same(a, b):
    return api.equivalent(a, parse(b)) is True


def test_trig_given_cos():
    assert sm("sin(x)^2", ["cos(x) == 1/2"]) == parse("3/4")
    assert sm("tan(x)^2", ["cos(x) == 1/2"]) == parse("3")
    assert sm("cos(2*x)", ["sin(x) == 1/3"]) == parse("7/9")


def test_never_larger_than_input():
    for t, q in [("x^2+y", "x^2+y^2==1"), ("a^3", "a^2==a+1"), ("1/x", "x^2==2"), ("x^5", "x^2-x-1==0"),
                 ("1/(a+1)", "a^2==a+1")]:
        r = sm(t, [q])
        assert api.leaf_count(r) <= api.leaf_count(parse(t))
    assert sm("x^2+y", ["x^2+y^2==1"]) == parse("x^2+y")


def test_reductions():
    assert same(sm("x^3+x", ["x^2==2"]), "3*x")
    assert same(sm("x^4+x^2+x", ["x^3==1"]), "x*(x+2)")
    assert same(sm("x^3+y^3", ["x+y==3"]), "27-9*x*y")
    assert same(sm("x^2+y^2", ["x+y==3"]), "9-2*x*y")


def test_linear_substitution_in_arguments():
    assert sm("sin(b)-2*sin(a)*cos(a)", ["b==2*a"]) == parse("0")
    assert sm("exp(b)-exp(a)^2", ["b==2*a"]) == parse("0")


def test_rational_functions():
    assert same(sm("1/(a+1)", ["a^2==a+1"], variables=[parse("a")]), "2-a")
    assert same(sm("(a+2)/(a+1)", ["a^2==a+1"], variables=[parse("a")]), "3-a")
    assert same(sm("(x^2+y)/(x^2-y)", ["x^2+y^2==1"], variables=[parse("y")]), "(y^2-y-1)/(y^2+y-1)")


def test_exp_and_radical():
    assert sm("exp(2*x)+exp(-x)", ["exp(x)==2"]) == parse("9/2")
    assert same(sm("sqrt(2)^3 + x", ["x == sqrt(2)"]), "3*x")


def test_variables_order_and_unchanged():
    assert same(sm("x^2+y", ["x^2+y^2==1"], variables=[parse("y")]), "-y^2+y+1")
    assert sm("z", ["x==1"]) == parse("z")


def test_equation_forms_and_inconsistent():
    from wolfsymb.calculus import Equation
    x = parse("x")
    assert sm("x^2", [Equation(x, parse("2"))]) == parse("4")
    assert sm("x^2", [api.eq(x, parse("2"))]) == parse("4")
    assert sm("x^2", [(x, parse("2"))]) == parse("4")
    with pytest.raises(ValueError):
        sm("x", ["x == 1", "x == 2"])


def test_simplify_modulo_option():
    assert api.simplify(parse("sin(x)^2"), modulo="cos(x)==1/2") == parse("3/4")


def test_script():
    from wolfsymb import script
    out = script.run_text("simplifyModulo(sin(x)^2, {cos(x) = 1/2})")
    assert out is not None
