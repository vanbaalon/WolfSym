"""Known gaps of the η-module found while porting the Konishi QSC pipeline
(examples/konishi_qsc.py, docs/docs/konishi-port.md). Each test is the minimal
reproducer and is expected to fail until the gap is closed."""

import pytest

import wolfsymb as ws
from wolfsymb.eta import EtaAlgebra

u = ws.symbol("u")
I = ws.I
E = EtaAlgebra(u)


@pytest.mark.xfail(strict=True, raises=ws.errors.UnsupportedDomainError,
                   reason="series of eta(u, 1) = I psi(-I u) at its pole u = 0: 'polygamma at a pole is not supported yet'")
def test_small_u_divergent_word_at_pole():
    # semantics.md (η-functions, Series): "At the poles a -> -i n, the shift relation is
    # applied first". For convergent words this works (eta(u, 2, 1) below); for words
    # starting with 1 the series goes through polygamma and fails. Expected, from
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
