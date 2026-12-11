"""N on nested radicals whose intermediate values sit on branch cuts (maintenance queue of the open-items plan):
the quartic x^4 + x + 1, whose Cardano/Ferrari roots contain cube roots of complex numbers. Plain ball arithmetic
cannot decide the side of a square root's cut there; the values go through Calcium (exact algebraic numbers) and a
ball is returned only when it has the digits asked for."""

import io

import numpy as np
import pytest

from wolfsymb import api
from wolfsymb.mathematica_bridge import Server


def test_quartic_roots_numerically():
    s = Server(out=io.StringIO()).session
    r = s.eval("N[x /. Solve[x^4 + x + 1 == 0, x], 20]")
    assert r["ok"], r.get("error")
    vals = [complex(t.split("`")[0].strip("(").replace(" ", "") + "j" if "I" not in t else
                    t.replace("`20", "").replace("*I", "j").replace("(", "").replace(")", "").replace(" ", "").replace("+-", "-"))
            for t in r["output"].strip("{}").split(", ")]
    want = sorted(np.roots([1, 0, 0, 1, 1]), key=lambda z: (round(z.real, 6), z.imag))
    got = sorted(vals, key=lambda z: (round(z.real, 6), z.imag))
    assert np.allclose(got, want, atol=1e-15)


def test_ball_has_the_digits_or_an_error():
    e = api.from_mathematica("Sqrt[-(2*(1/144*I*Sqrt[687] + 1/16)^(1/3) - Sqrt[2]/Sqrt[(1/144*I*Sqrt[687] + 1/16)^(1/3)"
                             " + 1/(3*(1/144*I*Sqrt[687] + 1/16)^(1/3))] + 2/(3*(1/144*I*Sqrt[687] + 1/16)^(1/3)))]")
    b = api.evaluate(e, backend="arb", digits=30)
    assert b.radius < 1e-29
    assert api.evaluate(api.parse("sqrt(2)"), backend="arb", digits=15).real == "1.41421356237310"   # rounded to 15 digits
