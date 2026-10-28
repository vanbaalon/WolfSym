"""Size bounds in front of the uninterruptible kernel calls of the Risch code (W10-15): the Rothstein-Trager resultant
(degree/leaf bound in risch._res_guard) and the Risch-Norman ansatz (monomial enumeration, equation system size). The
Python reference and the C++ core fail identically, promptly and with small memory."""
import itertools
import resource
import time

import pytest

import wolfsymb as w
from wolfsymb import risch, risch_native
from wolfsymb import _core

x = w.symbol("x")
P = w.parse
has_core = hasattr(_core, "risch_integrate_core")

# fuzz seeds 201/202 (W10-3): the resultant of the logarithmic part has degree 8..28 in t over big x-polynomials;
# before the guard the Python reference and the C++ core ran 10 s to minutes (up to 2 GB) in one FLINT call
HANGS = [
    "((-2 * x^2 - 2 * x - 3) / (x^2 + 3) - 2 * x / ((x - x^3 + 2) * (2 - x^2 - 2 * x)^3)) / (x + sin(x / 2) + sin(x + 1))",
    "((2 * x^2 - 2) / (x^2 + 2 * x - 3) + (2 * x^4 - 3 * x^3 + x^2 + 3) / ((3 * x^2 - 2 * x^3 - x - 3) * (2 * x - x^2 + 1) * (x + 1))) / (tan(2 * x) + tan(x + 1) + 1)",
    "((2 * x^2 - 3 * x + 3) / (x - 3 * x^2 + 1) + (x^4 - 3 * x^3 - 2 * x^2 - x - 3) / ((x^2 + x - 1) * (x + 2)^4)) / (sin(2 * x)^2 + sin(x + 1) + 1)",
    "((3 - 2 * x^2) / (2 * x^2 + 2 * x + 2) - 2 / ((3 * x^3 - 3 * x^2 - x + 1) * (x - 2 * x^2 - 3)^2)) / (sin(x)^3 + x)",
]
# risch_norman(special=True): 22 kernels of exponent bound 1 made 1.5 GB of exponent tuples before the cap of 360
NORMAN = [
    "(sinh(x^2)^2 + sinh(x + 1)) / ((3 * x^2 - 3 * x^3 + 3 * x - 3) * (-x - 2)^2)",
    "cosh(x) * (x^2 + 3 * x + 2) / ((x^3 + x^2 + 2 * x)^3 * (2 - 2 * x^2)^3 * (x + 3)^2)",
]


def modes():
    return [False, True] if has_core else [False]


def run(f, on, fn, *a):
    old = risch_native.set_enabled(on)
    try:
        return fn(*a)
    finally:
        risch_native.set_enabled(old)


def rss_mb():
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss      # bytes on macOS, kB on Linux
    return r / 2 ** 20 if r > 2 ** 24 else r / 2 ** 10


@pytest.mark.parametrize("text", HANGS)
def test_resultant_guard_fails_cleanly(text):
    f = P(text)
    res = []
    m0 = rss_mb()
    for on in modes():
        t0 = time.monotonic()
        res.append(run(f, on, risch.risch_integrate, f, x, time.monotonic() + 5))
        assert time.monotonic() - t0 < 2.0
    for r in res:
        assert r[0] == "undecided" and "resultant too large" in str(r[1])
    assert len({str(r) for r in res}) == 1
    assert rss_mb() - m0 < 1200      # growth of the process peak: other tests may have raised it already


@pytest.mark.parametrize("text", NORMAN)
@pytest.mark.parametrize("special", [False, True])
def test_norman_monomial_blowup(text, special):
    f = P(text)
    res = []
    m0 = rss_mb()
    for on in modes():
        t0 = time.monotonic()
        res.append(run(f, on, risch.risch_norman, f, x, special, time.monotonic() + 5, 120))
        assert time.monotonic() - t0 < 5.0
    assert all(r is None for r in res)
    assert rss_mb() - m0 < 1200      # growth of the process peak: other tests may have raised it already


def _reference_monomials(per, dgt, nlin, cap):
    monos = [()]
    for i in range(len(per)):
        monos = [m + (j,) for m in monos for j in range(per[i] + 1) if sum(m) + j <= dgt]
    if len(monos) + nlin > cap:
        monos = sorted(monos, key=sum)[:cap - nlin]
    return monos


@pytest.mark.parametrize("per,dgt,nlin,cap", [
    ([2, 1, 1], 4, 2, 360), ([3, 2, 2, 1], 5, 3, 20), ([1] * 7, 4, 1, 30), ([2, 2], 3, 5, 7), ([1] * 6, 6, 8, 4),
    ([4, 1, 1, 1, 1], 5, 10, 25), ([1, 1, 1], 3, 5, 3),
])
def test_monomial_enumeration_matches_the_reference_order(per, dgt, nlin, cap):
    assert risch._rn_monomials(per, dgt, nlin, cap) == _reference_monomials(per, dgt, nlin, cap)


def test_monomial_cap_is_a_clean_failure():
    assert risch._rn_monomials([1] * 40, 20, 0, 10 ** 9) is None      # millions of monomials needed
    assert len(risch._rn_monomials([1] * 40, 20, 0, 360)) == 360


def test_resultant_guard_leaves_moderate_calls_alone():
    for text in ["1/(x^3+x+1)", "1/(x^6-1)", "(x^3+2)/(x^2-2)^2", "1/(exp(x)+1)", "x/(x^4+1)"]:
        for on in modes():
            assert run(P(text), on, risch.risch_integrate, P(text), x)[0] == "elementary"
