"""Gröbner budgets (W9-8): a lex basis of a positive-dimensional system whose closure grows without bound fails fast
with a budget error instead of running for minutes and ending in "exponent above 65535" (or filling memory)."""
import time

import pytest

import wolfsymb as ws
from wolfsymb import parse

GENS = [parse(v) for v in "xyzw"]
SYSTEM = [parse(t) for t in (
    "5*w^2*z^2-3*w^2*z-w*x*y-w*z^2",
    "w^4+5*w^2*y^2+3*w*y*z+x^2",
    "x^2*y^2-5*x^4+2*y^4-5*w*x^2",
)]


def test_positive_dimensional_lex_fails_fast():
    t0 = time.time()
    with pytest.raises(Exception) as info:
        with ws.time_limit(60):
            ws.groebner_basis(SYSTEM, GENS, order="lex")
    assert "budget" in str(info.value).lower()
    assert time.time() - t0 < 40


def test_same_system_degrevlex_is_instant():
    t0 = time.time()
    G = ws.groebner_basis(SYSTEM, GENS, order="degrevlex")
    assert len(G) > 3 and time.time() - t0 < 5
