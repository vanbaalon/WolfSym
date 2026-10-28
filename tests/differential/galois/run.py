"""Galois groups of degree 8 to 11 against the groups the LMFDB states (see cases.py).

    .venv/bin/python tests/differential/galois/run.py [degree ...]

For every row: galois_group (cold: the module caches cleared), its TransitiveGroup label, the time, and the root
labelling (generators acting on the roots in Root order) checked numerically: the orbit sum of a random monomial over
the labelled group must be an integer (Stauduhar's criterion for Gal <= the labelled group; with the right order this
is equality). Mathematica 15 has no GaloisGroup implementation, so the LMFDB is the reference.
"""
from __future__ import annotations

import os
import random
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from cases import CASES  # noqa: E402


def _clear():
    from wolfsymb import galois
    galois._elements.clear()
    galois._cycle_types.clear()


def labelling_ok(cs, g, limit=60000):
    """The labelled group contains Gal: a random invariant of it is an integer at the roots (numerically)."""
    import mpmath
    from wolfsymb.galois import _closure
    from wolfsymb.algebraic import AlgNum
    gens = [tuple(i - 1 for i in p) for p in g.generators()]
    if g.order > limit:
        return None
    G = _closure(gens)
    n = len(cs) - 1
    lead = cs[-1]
    rng = random.Random(5)
    M = [rng.randrange(0, 3) for _ in range(n)]
    with mpmath.workdps(60):
        ys = []
        for r in AlgNum.all_roots([str(c) for c in cs]):
            en = r.enclosure(220)
            ys.append(mpmath.mpc(mpmath.mpf(en[0]), mpmath.mpf(en[1])) * lead)
        v = mpmath.mpc(0)
        for p in G:
            t = mpmath.mpc(1)
            for i, e in enumerate(M):
                if e:
                    t *= ys[p[i]] ** e
            v += t
        return abs(v.imag) < 1e-30 and abs(v.real - mpmath.nint(v.real)) < 1e-30


def main(degrees):
    from wolfsymb.galois import galois_group
    wrong = 0
    times = []
    bad_label = []
    for lab, cs, want in CASES:
        n = len(cs) - 1
        if degrees and n not in degrees:
            continue
        _clear()
        t = time.perf_counter()
        g = galois_group(list(cs))
        g.generators()
        dt = time.perf_counter() - t
        got = f"{g.degree}T{g.index}"
        ok = got == want
        wrong += not ok
        times.append(dt)
        lab_ok = labelling_ok(cs, g) if g.root_permutation() is not None else None
        if lab_ok is False:
            bad_label.append(lab)
        print(f"{lab:34} {want:6} {got:6} {'ok' if ok else 'WRONG':5} {1000 * dt:8.1f} ms  labelling "
              f"{'-' if lab_ok is None else ('ok' if lab_ok else 'BAD')}")
    times.sort()
    print(f"\nrows {len(times)}, wrong {wrong}, labelling failures {len(bad_label)} {bad_label}; time median "
          f"{1000 * times[len(times) // 2]:.1f} ms, max {1000 * times[-1]:.1f} ms")
    return wrong


if __name__ == "__main__":
    sys.exit(1 if main([int(a) for a in sys.argv[1:]]) else 0)
