"""Known gaps of the η-module found while porting the Konishi QSC pipeline
(examples/konishi_qsc.py, docs/docs/konishi-port.md). Each test is the minimal
reproducer; open gaps are strict xfails, closed ones stay as regression tests."""

import pytest

import wolfsymb as ws
from wolfsymb.eta import EtaAlgebra

u = ws.symbol("u")
I = ws.I
E = EtaAlgebra(u)


def test_small_u_divergent_word_at_pole():
    # semantics.md (η-functions, Series): "At the poles a -> -i n, the shift relation is
    # applied first", for divergent words (starting with 1) too. Expected, from
    # eta(u, 1) = 1/u + eta(u + I, 1) and eta(I, 1) = -I EulerGamma:
    assert E.small_u(ws.eta(u, 2, 1), order=0).truncate() == -ws.pi**2 / (6 * u) - I * ws.zeta(3)
    s = E.small_u(ws.eta(u, 1), order=1).truncate()
    assert ws.expand(s - (1 / u - I * ws.EulerGamma + ws.pi**2 * u / 6)) == 0


def test_small_u_divergent_word_workaround():
    # The workaround used in the port: apply the shift relation by hand.
    f = ws.eta(u, 1) * u + ws.eta(u, 1, 2)
    shifted = ws.substitute(E.shift(f, -I), {u: u + I})    # eta(u + I, ...) and explicit poles
    s = E.small_u(shifted, order=0).truncate()
    assert ws.expand(s - E.small_u(ws.eta(u + I, 1, 2) + 1 / u**2 * ws.eta(u + I, 1) + u * ws.eta(u + I, 1) + 1,
                                   order=0).truncate()) == 0


def test_small_u_divergent_word_direct_matches_workaround():
    f = ws.eta(u, 1) * u + ws.eta(u, 1, 2)
    shifted = ws.substitute(E.shift(f, -I), {u: u + I})
    assert ws.expand(E.small_u(f, order=0).truncate() - E.small_u(shifted, order=0).truncate()) == 0


def test_small_u_divergent_word_at_regular_lattice_point():
    # Taylor coefficients from regularised lattice values agree with the polygamma route:
    # eta_1 eta_1 = 2 eta_{1,1} + eta_2, eta_1(u) = I psi(-I u).
    e1 = I * ws.polygamma(0, -I * (u + I))
    lhs = ws.series(ws.eta(u + I, 1, 1), u, 0, 6).truncate()
    rhs = ws.series((e1**2 - ws.eta(u + I, 2)) / 2, u, 0, 6).truncate()
    assert ws.zeta_reduce(ws.expand(lhs - rhs)) == 0
