"""together: Henrici's algorithms and radicals of symbols (exact lift x = u^q)."""

import wolfsymb as ws
from wolfsymb import api

x, y, z = ws.symbols("x y z")
r = api.rational


def test_radicals_of_symbols_are_canonical():
    assert api.together(x ** r(1, 2) * x ** r(1, 2) - x) == 0
    assert api.together((x - 1) / (x ** r(1, 2) - 1)) == x ** r(1, 2) + 1
    assert api.together(1 / x ** r(7, 2) + x ** r(1, 2)) == (x ** 4 + 1) / x ** r(7, 2)
    p = ws.symbol("p", positive=True)
    assert api.together(p ** r(3, 2) / p ** r(1, 2) - p) == 0


def test_sums_over_shared_denominators():
    d = x ** 3 * y - y ** 2 * z + z ** 3 + 1
    e = (x + y) / d + (x - z) / d + 1 / (z * d)
    assert api.together(e - (z * (2 * x + y - z) + 1) / (z * d)) == 0
    # polynomial plus fraction, and a product that cancels against both denominators
    assert api.together(api.together(x + 1 / d) - (x * d + 1) / d) == 0
    assert api.together((d / (x + 1)) * ((x + 1) / d)) == 1


def test_sum_cancels_to_a_common_factor():
    # a/(x - 1) - a/(x + 1) = 2 a / (x^2 - 1), and terms whose sum cancels a denominator factor
    assert api.together(y / (x - 1) - y / (x + 1)) == 2 * y / (x ** 2 - 1)
    assert api.together(1 / (x * (x + 1)) + 1 / (x + 1)) == 1 / x
