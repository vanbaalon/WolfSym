"""ProductLog as a kernel function (read from Mathematica, differentiated, evaluated with Arb) and the two
integration routes of the maintenance queue: the substitution w = W(u) for integrands in W(a + b x) or W(a x^n),
and exp(c atanh(u)), exp(c acosh(u)), ... written algebraically (exact principal-branch identities). Every
antiderivative is checked at real and complex points with complex parameters."""

import pytest

import wolfsymb as w
from wolfsymb import api

x = api.symbol("x")


def _residuals(F, f):
    d = w.diff(F, x) - f
    ps = sorted(api.free_symbols(f) - {x}, key=str)
    out = []
    for t in ("1/3", "7/10", "3/2 + I/3", "-1/4 - I/2"):
        m = {x: api.from_mathematica(t)}
        m.update({p: api.from_mathematica(v) for p, v in zip(ps, ("3/2", "2/3 + I/5", "5/7", "1/5 + I/7"))})
        out.append(abs(complex(w.evaluate(api.substitute(d, m), backend="arb", digits=25))))
    return out


def test_product_log_is_a_kernel_function():
    W = api.from_mathematica("ProductLog[x]")
    assert str(W) == "productLog(x)"
    assert str(w.diff(W, x)) == "productLog(x) / (x * (productLog(x) + 1))"
    assert abs(complex(w.evaluate(api.from_mathematica("ProductLog[1]"), backend="arb", digits=20)) - 0.5671432904097838) < 1e-15
    assert abs(complex(w.evaluate(api.from_mathematica("ProductLog[-1, -1/5]"), backend="arb", digits=20)) + 2.5426413577735264) < 1e-14
    from wolfsymb.transsolve import product_log
    assert product_log(x) == W


@pytest.mark.parametrize("f", [
    "ProductLog[x]", "x ProductLog[x]", "ProductLog[x]/x",
    "1/ProductLog[a + b*x]^5", "x^2/(d + d*ProductLog[a + b*x])",              # benchmark I383, I384
    "1/(ProductLog[a*x^(1/3)]^2*(1 + ProductLog[a*x^(1/3)]))",                 # I385
    "1/(x^3*ProductLog[a*x^2]^2)", "ProductLog[a*x]/x^6",                      # I387, I395
])
def test_lambert_substitution(f):
    g = api.from_mathematica(f)
    assert max(_residuals(w.integrate(g, x), g)) < 1e-25


@pytest.mark.parametrize("f", [
    "(E^(2*ArcTanh[a*x])*(c - a^2*c*x^2))/x^3",                                # I336
    "E^(4*ArcTanh[a*x])/(c - c/(a^2*x^2))^2",                                  # I339
    "E^(3*ArcTanh[a + b*x])/x^2",                                              # I353
    "E^(2*ArcCoth[a*x])/(c - a^2*c*x^2)^2",                                    # I365
])
def test_exp_of_inverse_hyperbolic(f):
    g = api.from_mathematica(f)
    assert max(_residuals(w.integrate(g, x), g)) < 1e-25


def test_exp_of_inverse_rejects_a_region_only_answer():
    # the inner algebraic integral is valid for a x > 1 only (an integrator gap); the complex-point guard refuses it
    from wolfsymb.errors import UnsupportedDomainError
    with pytest.raises(UnsupportedDomainError):
        w.integrate(api.from_mathematica("1/(E^(3*ArcCoth[a*x])*(c - a^2*c*x^2)^4)"), x)


def test_tanh_identities_are_decided_canonically():
    # tanh was missing from the trigonometric heads of zero_test: benchmark I319 failed its verification
    from wolfsymb.calculus import zero_test
    e = api.from_mathematica("Tanh[c+d x]^3 - (Exp[2(c+d x)]-1)^3/(Exp[2(c+d x)]+1)^3")
    assert zero_test(e, True, False) == (True, "canonical")
    f = api.from_mathematica("Coth[c + d*x]^3*(a + b*Tanh[c + d*x]^2)^3")
    assert max(_residuals(w.integrate(f, x), f)) < 1e-20
