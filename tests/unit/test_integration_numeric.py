"""Numerical definite integration and the verification of definite results (integration plan P0)."""

from decimal import Decimal

import pytest

import wolfsymb as w
from wolfsymb.calculus import integrate
from wolfsymb.errors import UnsupportedDomainError
from wolfsymb.integration import integrate_numeric

x, a = w.symbols("x a")
p = w.symbol("p", positive=True)
r, oo, pi = w.rational, w.oo, w.pi


def close(ball, ref, digits=28):
    return abs(Decimal(ball.real) - Decimal(ref)) < Decimal(10) ** -digits * max(1, abs(Decimal(ref)))


CASES = [  # integrand, a, b, value (30 digits), certified by Arb's integrator?
    (w.sin(x), 0, pi, "2", True),
    (1 / (1 + x ** 2), 0, oo, "1.5707963267948966192313216916398", True),
    (w.sqrt(x), 0, 1, "0.66666666666666666666666666666667", True),                    # branch point at 0
    (1 / w.sqrt(1 - x ** 4), 0, 1, "1.3110287771460599052324197949455", True),          # elliptic, singular end
    (1 / w.sqrt((3 - x) * (2 - x) * (1 - x)), -oo, 0, "1.4538918709378163970791412520", True),   # G&R 3.131.1
    (1 / w.sqrt(x ** 4 + x ** 2 + 1), 0, 1, "0.84287517740629802143560182890", True),     # complex roots
    (w.abs(x - r(1, 3)), 0, 1, "0.27777777777777777777777777777778", True),               # split at the kink
    (w.floor(3 * x), 0, 1, "1", True),                                                    # split at the jumps
    (w.piecewise([(x ** 2, w.lt(x, r(1, 2)))], default=1 - x), 0, 1, "0.16666666666666666666666666666667", True),
    (w.log(x) / (1 + x), 0, 1, "-0.82246703342411321823620758332301", False),            # -pi^2/12, log end
    (w.sin(x) / x, 0, 1, "0.94608307036718301494135331382318", False),                    # removable singularity
    (w.exp(-x ** 2), -oo, oo, "1.7724538509055160272981674833411", False),
    (w.besselK(0, x), 0, oo, "1.5707963267948966192313216916398", False),                 # log end, exp tail
    (w.besselK(r(1, 3), x), 0, oo, "1.8137993642342178505940782576422", False),           # pi/sqrt(3)
]


@pytest.mark.parametrize("f,lo,hi,ref,certified", CASES, ids=[str(c[0])[:30] for c in CASES])
def test_numerical_integrals(f, lo, hi, ref, certified):
    v = integrate_numeric(f, x, lo, hi, 30)
    assert close(v, ref) and v.certified == certified


def test_backend_and_divergence():
    assert close(integrate(w.besselK(0, x), x, 0, oo, backend="arb"), "1.5707963267948966192313216916398")
    with pytest.raises(Exception):
        integrate_numeric(1 / x, x, 0, 1, 20)                                             # divergent


def test_convergence_conditions_instead_of_zero_powers():
    assert integrate(x ** a, x, 0, 1) == w.piecewise([(1 / (a + 1), w.lt(0, w.re(a + 1)))],
                                                       default=w.function("divergent", 0)())
    assert integrate(x ** p, x, 0, 1) == 1 / (p + 1)
    assert integrate(w.exp(-a * x), x, 0, oo) == w.piecewise([(1 / a, w.lt(0, w.re(a)))],
                                                               default=w.function("divergent", 0)())
    assert integrate(w.exp(-p * x), x, 0, oo) == 1 / p


def test_definite_results_are_checked_numerically(monkeypatch):
    import wolfsymb.calculus as c
    real_at = c._at
    monkeypatch.setattr(c, "_at", lambda F, xx, pt, side, conds=None: real_at(F, xx, pt, side, conds) + (1 if pt == 1 else 0))
    with pytest.raises(UnsupportedDomainError, match="disagrees with the numerical integral"):
        integrate(x ** 2, x, 0, 1)                                                        # a wrong value is caught


def test_substitution_symbols_do_not_collide():
    # nested substitutions used to reuse one temporary symbol and return 0
    for f in (w.exp(x) / (1 + w.exp(2 * x)), w.log(x) / (1 - x)):
        try:
            F = integrate(f, x)
        except UnsupportedDomainError as ex:
            assert "no antiderivative" in str(ex)
        else:
            assert F != 0
