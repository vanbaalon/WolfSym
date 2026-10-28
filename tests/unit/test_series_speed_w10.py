"""Series of reciprocals with closed-constant coefficients stays on the rational-function ring (W10-9).

1/(log(sqrt(sin(sqrt(sqrt(w)+1))^2 + exp(2 sqrt(w))))^2 + (pi/2 + atan(...))^2) used to fall back to the expression
ring (cos(1), sin(1), atan(1/sin(1)) ... were not atoms of the first rational-function attempt) and spent 0.25 s in
together() on the final coefficients; the driver now learns the missing atoms and retries.
"""
import time

import wolfsymb as ws
from wolfsymb import _core

w = ws.parse("w")
LOG = "log(sqrt(sin(sqrt(sqrt(w) + 1))^2 + exp(2 * sqrt(w))))"
ATAN = "(pi / 2 + atan(exp(sqrt(w)) / sin(sqrt(sqrt(w) + 1))))"
LEAD = "4 / (pi^2 + 4 * pi * atan(1 / sin(1)) + 4 * atan(1 / sin(1))^2 + 4 * log(sqrt(sin(1)^2 + 1))^2)"


def _parts(src):
    t = time.perf_counter()
    r = _core.series_parts(ws.parse(src), w, 0, False, 2, 1)
    return r, time.perf_counter() - t


def test_reciprocal_leading_coefficient_and_speed():
    _parts(f"1/({LOG}^2 + {ATAN}^2)")
    r, dt = _parts(f"1/({LOG}^2 + {ATAN}^2)")
    assert str(r).startswith("[" + LEAD)
    assert dt < 0.08  # 0.25 s before


def test_gruntz_shaped_quotient_speed():
    r, dt = _parts(f"{LOG}/({LOG}^2 + {ATAN}^2)")
    assert len(r) == 1 and dt < 0.08


def test_atoms_learned_for_simple_cases():
    # sin(1 + t): cos(1) is met after the first attempt
    x = ws.parse("x")
    s = ws.series(ws.parse("1/(sin(1 + x) + exp(1))"), x, 0, 2)
    assert "cos(1)" in str(s)
