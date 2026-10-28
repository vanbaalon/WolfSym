"""solve_linear with several parameters: the parameter-ring elimination (default) equals the elimination in the
system's own space, solutions are exact, and inconsistency is detected."""
import random

import wolfsymb as w
from wolfsymb.algebra import solve_linear


def _system(rng, m, n, params, inconsistent=False):
    xs = [w.symbol(f"u{i}") for i in range(n)]
    ps = [w.parse(p) for p in params]
    sol = [rng.randint(-3, 3) * ps[0] + rng.randint(0, 2) for _ in range(n)]
    eqs = []
    for _ in range(m):
        row = [rng.randint(-2, 2) * ps[rng.randrange(len(ps))] ** rng.randint(0, 2) + rng.randint(-2, 2)
               if rng.random() < 0.5 else 0 for _ in range(n)]
        eqs.append(sum(c * x for c, x in zip(row, xs)) - sum(c * s for c, s in zip(row, sol)))
    if inconsistent:
        eqs.append(eqs[0] + ps[1])
    return eqs, xs


def test_paramring_matches_plain_elimination():
    rng = random.Random(5)
    for params in (["a", "b"], ["cos(2)", "sin(2)"], ["a", "b", "c"]):
        for m, n, bad in ((12, 8, False), (14, 10, False), (14, 10, True)):
            eqs, xs = _system(rng, m, n, params, bad)
            r1 = solve_linear(eqs, xs, "paramring")
            r2 = solve_linear(eqs, xs, "elimination")
            assert r1.consistent == r2.consistent == (not bad)
            if r1.consistent:
                assert dict(r1) == dict(r2)
                assert r1.nonzero_pivots == r2.nonzero_pivots
                for e in eqs:
                    assert w.simplify(w.substitute(e, dict(r1))) == 0


def test_inconsistent_generic_system():
    a, b, u = w.symbol("a"), w.symbol("b"), w.symbol("u")
    assert not solve_linear([a * u - 1, b * u - 1], [u]).consistent
    assert solve_linear([a * u - b, 2 * a * u - 2 * b], [u]).consistent
