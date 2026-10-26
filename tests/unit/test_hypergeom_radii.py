"""Radii at any magnitude (gap 4): api.Ball carries the exact radius (``rad`` = "m e", m * 2^e) next to the double
``radius`` (an upper bound that saturates at 2^-1000 / inf), HyperResult and CBall use exact exponents, so very high
precision and huge / tiny values report correct radii and digits."""

import math
from fractions import Fraction as R

from wolfsymb import api, evaluate, exp, hyper_eval, hypergeometric1F1, hypergeometric2F1, hypergeometricU, number
from wolfsymb.hypergeom.continuation import CBall, rad_text


def test_ball_exact_radius_from_arb():
    b = evaluate(hypergeometric2F1(R(1, 3), R(1, 2), R(5, 4), R(1, 3)), backend="arb", digits=1000)
    assert b.radius == 2.0 ** -1000 * (1 + 2 ** -29) or b.radius >= 2.0 ** -1000       # the double saturates
    assert b.radius_log10 < -1000 and b.radius_exact < R(1, 10 ** 1000)
    assert b.radius_text.endswith(f"e{math.floor(b.radius_log10):+d}")
    big = evaluate(exp(number(1000)), backend="arb", digits=20)
    assert big.radius == math.inf and 400 < big.radius_log10 < 420               # 1.97e434 with 20 digits
    assert "radius=" in repr(big) and "inf" not in repr(big)
    tiny = evaluate(exp(number(-1000)), backend="arb", digits=20)
    assert -470 < tiny.radius_log10 < -450
    assert evaluate(number(3), backend="arb").radius_text == "0"
    # positional construction (6 fields) still works; the exact radius then comes from the double
    old = api.Ball("1", "0", 0.5, 1.0, 0.0, True)
    assert old.radius_exact == R(1, 2) and old.radius_text == "5.00e-1"


def test_hyperresult_radii_beyond_the_double_range():
    r = hyper_eval(hypergeometric2F1(R(1, 3), R(1, 2), R(5, 4), R(1, 3)), digits=1000)
    assert r.value.radius_log10 < -1000 and r.enclosure.accuracy_digits() > 1000
    assert r.value.radius_exact >= r.enclosure.radius_exact              # the Ball still encloses the CBall
    h = hyper_eval(hypergeometric1F1(1000, R(1, 2), 1000), digits=20)    # ~1.77e1120
    assert 1090 < h.value.radius_log10 < 1100 and h.enclosure.accuracy_digits() >= 20
    u = hyper_eval(hypergeometricU(1000, R(1, 2), 1000), digits=20)      # ~6.9e-3253
    assert -3290 < u.value.radius_log10 < -3270 and "W_PRECISION" not in u.warnings


def test_cball_exact_exponents():
    c = CBall(R(3, 2 ** 5000), 0, R(1, 2 ** 5100))
    assert abs(c.accuracy_digits() - math.log10(3 * 2 ** 100)) < 1e-9
    assert c.radius == 5e-324 and c.radius_exact == R(1, 2 ** 5100)
    assert "e-1536" in str(c) and c.ball().radius_log10 < -1530
    assert rad_text(R(1, 3)) != "0 0" and api.Ball("0", "0", 0, 0, 0, True, rad_text(R(1, 3))).radius_exact >= R(1, 3)
