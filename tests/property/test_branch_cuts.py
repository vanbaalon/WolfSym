"""Series and limits at branch cuts with complex coefficients (audit A1/A8): every
expansion is checked against direct ball evaluation on the side of approach."""

import random

import pytest

import wolfsymb as ws

x = ws.symbol("x")
I = ws.I


def cases(seed=5, n=60):
    rng = random.Random(seed)
    out = []
    for _ in range(n):
        lead = rng.choice([-1, -2, ws.rational(-1, 2), 3, I, -I])
        c1 = rng.randint(-3, 3) + rng.randint(-3, 3) * I
        c2 = rng.randint(-3, 3) + rng.randint(-3, 3) * I
        arg = lead + c1 * x ** rng.randint(1, 3) + c2 * x**4
        f = rng.choice([ws.log(arg), ws.sqrt(arg), arg ** ws.rational(1, 3), arg ** ws.rational(-3, 2), ws.log(arg) * ws.sqrt(arg)])
        out.append(f)
    return out


@pytest.mark.parametrize("side", [1, -1])
@pytest.mark.parametrize("i", range(60))
def test_series_matches_evaluation_on_the_side(i, side):
    f = cases()[i]
    try:
        s = ws.series(f, x, 0, 8, side=side)
    except ws.errors.UnsupportedDomainError:
        pytest.skip("undecidable branch side")
    xx = ws.rational(side, 400)  # well inside the radius of convergence
    d = ws.evaluate(ws.substitute(s.truncate(), {x: xx}) - ws.substitute(f, {x: xx}), backend="arb", digits=15)
    assert abs(complex(float(d.real), float(d.imag))) < 1e-9, (f, s)
