"""Real-root refinement when an isolating interval ends exactly on a neighbouring root.

(x+3)(2x-5)(x^2-13): for f(-x) the interval around sqrt(13) started at the exact root 3, and
the bisection converged onto 3, so real() returned -3 twice and lost -sqrt(13).
"""
import random

from wolfsymb import _core, number


def _roots(coeffs, real_only):
    m = [number(c) for c in coeffs]
    dm = [k * c for k, c in enumerate(m)][1:]
    return _core.evaluate_at_roots(m, [], dm, 20, real_only)


def _check(coeffs):
    allr = sorted(r[0][2] for r in _roots(coeffs, False) if abs(r[0][3]) < 1e-12)
    real = [r[0][2] for r in _roots(coeffs, True)]
    assert len(real) == len(allr)
    assert all(abs(a - b) < 1e-9 for a, b in zip(allr, real))


def test_interval_ending_on_neighbouring_root():
    _check([195, -13, -41, 1, 2])


def test_random_integer_roots_next_to_quadratic_irrationals():
    rng = random.Random(1)
    for _ in range(100):
        rs = rng.sample([-8, -4, -3, -2, -1, 1, 2, 3, 4, 5, 8], 3)
        q = rng.choice([2, 3, 5, 7, 13, 17])
        p = [-q, 0, 1]  # x^2 - q, ascending coefficients
        for r in rs:
            p = [(p[i - 1] if i else 0) - r * (p[i] if i < len(p) else 0) for i in range(len(p) + 1)]
        _check(p)
