"""series(gamma) keeps its form (pi^2/12, not zeta(2)/2) and is memoized and tight (W10-6)."""
import time

from wolfsymb import symbol, gamma, series, number, rational
from wolfsymb import series_gamma as sg

x = symbol("x")


def test_gamma_zero_form():
    t = str(series(gamma(x), x, 0, 3).truncate())
    assert "pi^2 / 12" in t and "zeta(2)" not in t


def test_short_exponent_equals_long():
    for z0 in (0, 1, -2, rational(1, 2)):
        for order in (1, 3, 6):
            a = series(gamma(x), x, z0, order).truncate()
            sg._SERIES_CACHE.clear()
            sg._taylor_exponent.cache_clear()
            assert str(a) == str(series(gamma(x), x, z0, order).truncate())


def test_memo_is_fast():
    series(gamma(x), x, 0, 5)
    t = time.perf_counter()
    for _ in range(200):
        series(gamma(x), x, 0, 5)
    assert (time.perf_counter() - t) / 200 < 1.8e-4
