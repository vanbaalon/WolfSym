"""HG-03: special cases of the hypergeometric heads through hyper_simplify (wolfsymb/hypergeom/special.py).

HGE-1 §12.1 (terminating polynomial) and §12.3 (special values and identities), every rule checked
numerically against the heads' certified values (also on the branch cuts), and every precondition checked:
a rule never fires outside it."""

import mpmath as mp
import pytest

import wolfsymb as w
from wolfsymb import errors
from wolfsymb.hypergeom import hyper, hyper_simplify
from wolfsymb.hypergeom.special import RULES

r, I = w.rational, w.I
x = w.symbol("x")
a, b, c = w.symbols("a b c")


def cval(e, digits=30):
    bl = w.evaluate(e, backend="arb", digits=digits)
    mp.mp.dps = digits + 10
    return mp.mpc(bl.real, bl.imag)


def close(e1, e2, digits=30):
    v1, v2 = cval(e1, digits), cval(e2, digits)
    return abs(v1 - v2) <= mp.mpf(10) ** (3 - digits) * max(1, abs(v1))


def rules_of(e, **kw):
    out, log = hyper_simplify(e, explain=True, **kw)
    return out, [rule for _, rules in log for rule in rules]


# ---------------------------------------------------------------- HGE §12.1, §12.3

def test_hge_12_1_terminating_special_case_is_polynomial():
    assert hyper_simplify(hyper([-2, b], [c], x)) == 1 - 2 * b * x / c + b * (b + 1) * x * x / (c * (c + 1))


def test_hge_12_3_special_values():
    z = r(1, 5)
    assert hyper_simplify(hyper([], [], z) - w.exp(z)) == 0
    assert hyper_simplify(hyper([1, 1], [2], z) + w.log(1 - z) / z) == 0
    assert hyper_simplify(hyper([r(1, 2), r(1, 2)], [2], 1) - 4 / w.pi) == 0              # Gauss, Re(c-a-b) > 0
    m = r(1, 3)
    assert hyper_simplify(hyper([r(1, 2), r(1, 2)], [1], m) - 2 * w.ellipticK(m) / w.pi) == 0   # parameter m
    # ... and numerically, by the heads' certified values
    assert close(hyper([], [], z), w.exp(z)) and close(hyper([1, 1], [2], z), -w.log(1 - z) / z)
    assert close(hyper([r(1, 2), r(1, 2)], [2], 1), 4 / w.pi)
    assert close(hyper([r(1, 2), r(1, 2)], [1], m), 2 * w.ellipticK(m) / w.pi)


# ---------------------------------------------------------------- every rule, numerically

z1, z2 = r(2, 7) + I / 3, r(-3, 2) + r(1, 5) * I
u = w.symbol("u")
CASES = [
    # (expression, rule, numeric points for the free symbols)
    (hyper([a, r(1, 3)], [r(1, 3)], x), "cancel", {a: r(2, 5), x: z1}),
    (hyper([-3, b], [c], x), "terminating", {b: r(1, 3), c: r(-7, 2), x: r(9, 2)}),
    (hyper([-3, b], [-5], x), "terminating", {b: r(1, 3), x: r(-9, 2)}),
    (hyper([-2, b, r(1, 2)], [c, r(5, 3)], x), "terminating", {b: r(1, 3), c: r(7, 2), x: r(5, 1)}),
    (hyper([], [], x), "0F0", {x: z2}),
    (hyper([a], [], x), "1F0", {a: r(1, 3), x: z2}),
    (hyper([1, 1], [2], x), "log", {x: z1}),
    (hyper([1, 1], [2], x), "log", {x: r(3)}),                       # on the cut (continuous from below)
    (hyper([r(1, 2), 1], [r(3, 2)], -x ** 2), "atan", {x: r(1, 3) + I / 2}),
    (hyper([r(1, 2), 1], [r(3, 2)], -u ** 2), "atan", {u: 2 * I}),   # -u^2 = 4 on the cut
    (hyper([r(1, 2), 1], [r(3, 2)], x), "atan", {x: z2}),
    (hyper([r(1, 2), 1], [r(3, 2)], x), "atan", {x: r(4)}),
    (hyper([r(1, 2), r(1, 2)], [r(3, 2)], x), "asin", {x: z1}),
    (hyper([r(1, 2), r(1, 2)], [r(3, 2)], x), "asin", {x: r(9, 4)}),
    (hyper([r(1, 2), r(1, 2)], [r(3, 2)], -x ** 2), "asin", {x: r(3, 2) + I / 5}),
    (hyper([1], [2], x), "expm1", {x: z2}),
    (hyper([], [b], x), "bessel0F1", {b: r(1, 3), x: z1}),
    (hyper([], [b], -x ** 2 / 4), "bessel0F1", {b: r(5, 2), x: r(3) + I}),
    (hyper([], [b], x), "bessel0F1", {b: r(-5, 2), x: r(-7, 1)}),     # on the cut of the Bessel form
    (hyper([], [b], x, regularized=True), "bessel0F1", {b: r(1, 3), x: z2}),
    (hyper([a], [2 * a], x), "bessel1F1", {a: r(2, 7), x: z2}),
    (w.hypergeometricU(a, 2 * a, x), "besselU", {a: r(2, 7), x: z1}),
    (w.hypergeometricU(a, a + 1, x), "Upower", {a: r(2, 7), x: z2}),
    (w.hypergeometricU(r(1, 2), r(1, 2), x), "Uerfc", {x: z1}),
    (w.hypergeometricU(r(1, 2), r(1, 2), x), "Uerfc", {x: r(-3, 1)}),  # on U's cut
    (hyper([r(1, 2)], [r(3, 2)], x), "erf", {x: z2}),
    (hyper([r(1, 2)], [r(3, 2)], -x ** 2), "erf", {x: r(3, 2) - I / 3}),
    (hyper([a], [a + 1], x), "gammaInc", {a: r(2, 7), x: z1}),
    (hyper([a], [a + 1], x), "gammaInc", {a: r(-5, 3), x: r(4)}),      # (-x)^(-a) and E_{1-a}(-x) on their cuts
    (hyper([r(1, 2), r(1, 2)], [1], x), "ellipticK", {x: z2}),
    (hyper([r(1, 2), r(1, 2)], [1], x), "ellipticK", {x: r(5)}),     # on the cut
    (hyper([r(-1, 2), r(1, 2)], [1], x), "ellipticE", {x: z1}),
    (hyper([r(-1, 2), r(1, 2)], [1], x), "ellipticE", {x: r(5)}),
    (hyper([r(1, 3), r(1, 4)], [r(5, 2)], 1), "gauss", {}),
    (hyper([a, b], [a + b + r(3, 2)], 1), "gauss", {a: r(1, 3), b: r(-2, 7)}),
    (hyper([a, b], [1 + a - b], -1), "kummer", {a: r(1, 3), b: r(2, 7)}),
    (hyper([r(7, 3), r(-2, 5)], [1 + r(7, 3) + r(2, 5)], -1), "kummer", {}),
    (hyper([a, b], [(a + b + 1) / 2], r(1, 2)), "gauss2", {a: r(1, 3), b: r(2, 7)}),
    (hyper([a, 1 - a], [c], r(1, 2)), "bailey", {a: r(1, 3), c: r(9, 7)}),
    (hyper([a, 1 - a], [1], x), "legendre", {a: r(2, 7), x: z1}),           # = P_(-a)(1 - 2x)
    (hyper([a, 1 - a], [1], x), "legendre", {a: r(-5, 3), x: r(4)}),        # on the cut z > 1, as Arb's Legendre P
    (hyper([1, 1], [0], x, regularized=True), "regularizedShift", {x: z1}),
    (hyper([r(1, 3), 1], [-1], x, regularized=True), "regularizedShift", {x: z2}),
]


@pytest.mark.parametrize("k", range(len(CASES)))
def test_rule_holds_numerically(k):
    e, rule, at = CASES[k]
    out, rules = rules_of(e)
    assert rule in rules, f"{rule} did not fire on {e}: {rules}"
    lhs, rhs = w.substitute(e, at) if at else e, w.substitute(out, at) if at else out
    assert close(lhs, rhs), f"{rule}: {e} -> {out} differs at {at}"


def test_every_rule_is_exercised():
    fired = {rule for _, rule, _ in CASES}
    assert fired == set(RULES), set(RULES) - fired


# ---------------------------------------------------------------- preconditions

def test_preconditions_are_never_bypassed():
    # Gauss's sum only when Re(c - a - b) > 0 is decided
    for e in [hyper([1, 1], [2], 1), hyper([a, b], [c], 1), hyper([r(1, 2), r(3, 2)], [2], 1)]:
        assert "gauss" not in rules_of(e)[1]
    # Kummer's theorem needs c = 1 + a - b and finite Gamma factors
    assert "kummer" not in rules_of(hyper([a, b], [c], -1))[1]
    assert rules_of(hyper([-2, r(1, 2)], [r(-3, 2)], -1))[1] == ["terminating"]   # terminating comes first
    # a terminating upper parameter after a lower pole: a genuine pole, left alone
    e = hyper([-6, b], [-5], x)
    assert hyper_simplify(e) == e
    with pytest.raises(errors.ParameterPole):
        w.evaluate(w.substitute(e, {b: r(1, 3), x: r(1, 2)}), backend="arb")
    # no cancellation of a non-positive integer pair (the series is a truncated one)
    e = hyper([-2, b], [-2], x)
    out, rules = rules_of(e)
    assert rules == ["terminating"] and out == 1 + b * x + b * (b + 1) * x ** 2 / 2
    # the ordinary function at a lower pole is never rewritten (not even through Gamma(b) * regularized)
    for e in [hyper([], [-1], x), hyper([r(1, 3)], [-2], x), hyper([r(1, 2), r(1, 2)], [0], x)]:
        assert hyper_simplify(e) == e
    # regularized with a lower pole: only the exact shift, never pFq / Gamma(b)
    e = hyper([r(1, 3)], [-2], x, regularized=True)
    assert hyper_simplify(e) == e
    # max_degree bounds the polynomial expansion
    e = hyper([-30, b], [c], x)
    assert hyper_simplify(e, max_degree=10) == e and hyper_simplify(e, max_degree=40) != e
    # unrelated expressions are untouched
    assert hyper_simplify(w.sin(x) + 1) == w.sin(x) + 1


def test_regularized_closed_forms():
    out = hyper_simplify(w.hypergeometric2F1Regularized(1, 1, 2, x))
    assert out == -w.log(1 - x) / x          # 1/Gamma(2) = 1
    out = hyper_simplify(w.hypergeometric2F1Regularized(1, 1, 0, x))
    assert out == x / (1 - x) ** 2
    assert hyper_simplify(w.hypergeometric2F1Regularized(-3, b, -5, x)) == 0       # all terms vanish
    assert close(w.substitute(w.hypergeometric2F1Regularized(-3, b, -2, x), {b: r(1, 3), x: z1}),
                 w.substitute(hyper_simplify(w.hypergeometric2F1Regularized(-3, b, -2, x)), {b: r(1, 3), x: z1}))


def test_nested_and_explain():
    e = w.sin(hyper([1, 1], [2], x)) + hyper([], [], 2 * x)
    out, log = hyper_simplify(e, explain=True)
    assert out == w.sin(-w.log(1 - x) / x) + w.exp(2 * x)
    assert sorted(r for _, rules in log for r in rules) == ["0F0", "log"]
