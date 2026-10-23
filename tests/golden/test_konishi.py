"""Konishi anomalous dimension from the weak-coupling QSC (examples/konishi_qsc.py).

Golden values: N. Gromov's prototype WeakCoupling4.nb (cells 165, 166, 168, built on
QSCWeakCoupling2.m), which agree with the known four- and five-loop Konishi results,
and the 50-digit numerical series of cell 95.

Order ``ord`` of the iteration fixes g^(ord + 2) up to ord = 6; as in the prototype
(cell 167), order 8 leaves g^10 open (delta(5) stays free with the gluing truncated at
u^6) and order 10 fixes it. Delta through g^8 (order 6) runs in a few seconds; through
g^10 (order 10, about two minutes) it is marked slow and runs only with WOLFSYMB_SLOW=1.
"""

import importlib.util
import os
import pathlib

import mpmath as mp
import pytest

import wolfsymb as ws

_path = pathlib.Path(__file__).parents[2] / "examples" / "konishi_qsc.py"
_spec = importlib.util.spec_from_file_location("konishi_qsc", _path)
konishi_qsc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(konishi_qsc)

z3, z5, z7 = ws.zeta(3), ws.zeta(5), ws.zeta(7)
GOLDEN = {
    0: ws.number(4),
    2: ws.number(12),
    4: ws.number(-48),
    6: ws.number(336),
    8: 576 * z3 - 1440 * z5 - 2496,
    10: -96 * (-72 * z3 + 54 * z3**2 + 90 * z5 - 315 * z7 - 158),
}
# WeakCoupling4.nb, cell 95 (numerical QSC fit, 50 digits)
NUMERIC = {
    8: mp.mpf("-3296.7911911865263855269171194675340073215644196946"),
    10: mp.mpf("37519.47055914978595220692682830079623833379583617"),
}

slow = pytest.mark.skipif(not os.environ.get("WOLFSYMB_SLOW"), reason="slow: set WOLFSYMB_SLOW=1")


def _check(delta, upto):
    for p in range(0, upto + 1, 2):
        assert p in delta, f"g^{p} not fixed"
        assert ws.expand(delta[p] - GOLDEN[p]) == 0, f"g^{p}: {delta[p]} != {GOLDEN[p]}"
        if p in NUMERIC:
            v = ws.evaluate(delta[p], backend="arb", digits=40)
            assert abs(mp.mpf(str(v.real)) - NUMERIC[p]) < mp.mpf(10) ** -30


def test_konishi_through_g8():
    delta, k = konishi_qsc.konishi_delta(6, check=True)
    _check(delta, 8)


@slow
@pytest.mark.slow
def test_konishi_through_g10():
    delta, k = konishi_qsc.konishi_delta(10)
    _check(delta, 10)
    assert 12 not in delta          # not final at order 10, as in the prototype (cell 168)
