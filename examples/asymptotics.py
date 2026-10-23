"""Asymptotic expansions: Stirling, Stieltjes constants, reversion, weighted truncation."""
from fractions import Fraction

from wolfsymb import exp, gamma, inverse_series, limit, oo, series, series_weighted, symbols, zeta

u, x, eps, g = symbols("u x eps g")
print(series(gamma(u + Fraction(1, 2)) / gamma(u), u, oo, 3))
print(series(zeta(1 + eps), eps, 0, 2))
print("Lambert W:", inverse_series(series(x * exp(x), x, 0, 6)))
print(series_weighted(1 / (u - g**2 - g / u), {g: Fraction(1, 2), u: 1}, 4, points={u: oo}))
print(limit(x * ((1 + 1 / x) ** x - exp(1)), x, oo))
