"""Component geometry with trigonometric canonical forms: the Kerr benchmark (round-2 plan B2)."""

import time

import wolfsymb as w
from wolfsymb.geometry import Metric, simplify_full

t, r, th, ph, M, a, Q = w.symbols("t r th ph M a Q")


def kerr(charge=0):
    S = r ** 2 + a ** 2 * w.cos(th) ** 2
    D = r ** 2 - 2 * M * r + a ** 2 + charge ** 2
    f = 2 * M * r - charge ** 2
    return Metric([[-(1 - f / S), 0, 0, -f * a * w.sin(th) ** 2 / S],
                   [0, S / D, 0, 0],
                   [0, 0, S, 0],
                   [-f * a * w.sin(th) ** 2 / S, 0, 0, (r ** 2 + a ** 2 + f * a ** 2 * w.sin(th) ** 2 / S) * w.sin(th) ** 2]],
                  [t, r, th, ph])


def test_kerr_is_ricci_flat_and_its_kretschmann_scalar_is_compact():
    t0 = time.perf_counter()
    m = kerr()
    assert all(x == 0 for row in m.ricci() for x in row)
    K = m.kretschmann()
    assert time.perf_counter() - t0 < 10
    c = w.cos(th)
    known = 48 * M ** 2 * (r ** 6 - 15 * a ** 2 * r ** 4 * c ** 2 + 15 * a ** 4 * r ** 2 * c ** 4 - a ** 6 * c ** 6) / \
        (r ** 2 + a ** 2 * c ** 2) ** 6
    assert simplify_full(K - known) == 0 and w.leaf_count(K) < 200


def test_kerr_newman_has_the_maxwell_ricci_scalar():
    m = kerr(Q)
    assert m.ricci_scalar() == 0                                   # traceless Maxwell stress tensor
    assert any(x != 0 for row in m.ricci() for x in row)


def test_trig_canonical_form_keeps_familiar_shapes():
    assert simplify_full(r ** 2 * w.sin(th) ** 2) == r ** 2 * w.sin(th) ** 2
    assert simplify_full(w.sin(th) ** 2 + w.cos(th) ** 2 - 1) == 0
    assert simplify_full(w.tan(th) * w.cos(th) - w.sin(th)) == 0
