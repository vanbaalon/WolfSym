"""Structured batches: per-point statuses in compiled code and the Arb batch evaluator (GFX-CORE-005)."""

import time

import numpy as np

import wolfsymb as w
from wolfsymb import codegen

x, y, u = w.symbols("x y u")
r, I, pi = w.rational, w.I, w.pi
S = {name: k for k, name in enumerate(w.BATCH_STATUS)}


def test_regular_field_agrees_with_scalar_evaluate_and_compiled_code():
    outs = [w.sin(x) * w.exp(y), w.log(1 + x ** 2 + y ** 2), w.atan2(y, x)]
    grid = [[r(i, 4), r(j, 3)] for i in range(1, 5) for j in range(-2, 3)]
    res = w.evaluate_batch(outs, [x, y], grid, digits=25)
    assert res.counts()["finite"] == len(grid) * len(outs) and res.certified.all()
    for k, (a, b) in enumerate(grid):
        for j, e in enumerate(outs):
            assert res.ball(k, j).real == w.evaluate(w.substitute(e, {x: a, y: b}), backend="arb", digits=25).real
    f = codegen.compile(outs, [x, y])
    pts = np.array([[float(a.to_python()), float(b.to_python())] for a, b in grid])
    vals, st = f(pts, status=True)
    assert (st == S["finite"]).all() and np.allclose(vals, res.values.real, atol=1e-14)


def test_a_pole_and_a_cut_do_not_discard_the_batch():
    outs = [1 / (x - y), w.arg(x + I * y), w.sqrt(x)]
    grid = [[r(i, 2), r(j, 2)] for i in range(-2, 3) for j in range(-2, 3)]
    res = w.evaluate_batch(outs, [x, y], grid, digits=20)
    st = res.status
    for k, (a, b) in enumerate(grid):
        assert st[k, 0] == (S["nonfinite"] if a == b else S["finite"])           # only the diagonal
        assert st[k, 1] == (S["domainInvalid"] if a == b == 0 else S["finite"])  # arg(0) undefined
        assert st[k, 2] == S["finite"]                                          # principal sqrt
    on_cut = grid.index([-1, 0])
    assert res.ball(on_cut, 1).real.startswith("3.14159265358979")            # arg(-1) = pi, upper side
    assert "arg(0)" in res.message(grid.index([0, 0]), 1)
    assert np.isnan(res.values[grid.index([1, 1]), 0])


def test_complex_points_floats_and_closed_values():
    res = w.evaluate_batch([w.exp(u), w.re(u), w.floor(u)], [u], [[1 + 2j], [0.5], [pi / 3], [r(-7, 2)]])
    assert abs(complex(res.ball(0, 0)) - np.exp(1 + 2j)) < 1e-14
    assert res.ball(1, 1).real.startswith("0.5")                             # floats: exact binary values
    assert res.ball(2, 0).real.startswith("2.849653908226")                  # exp(pi/3)
    assert res.status_name(0, 2) == "domainInvalid" and "real" in res.message(0, 2)
    assert res.ball(3, 2).real.startswith("-4")


def test_mixed_statuses_and_unsupported_outputs():
    f = w.function("f", 1)
    res = w.evaluate_batch([f(x), w.diff(f(x), x), x * y, w.log(x)], [x], [[1], [0]])
    assert [res.status_name(0, j) for j in range(4)] == ["unsupported"] * 3 + ["finite"]
    assert "declared function" in res.message(0, 0) and "derivative" in res.message(0, 1)
    assert "'y' is not an input" in res.message(0, 2)
    assert res.status_name(1, 3) == "nonfinite"                               # log(0)
    eta = w.evaluate_batch([w.eta(u, 2, 1), w.eta(u, 2)], [u], [[r(1, 2)], [2]], digits=15)
    assert not eta.certified[:, 0].any() and eta.certified[:, 1].all()      # estimated tails stay flagged


def test_shared_subexpressions_are_evaluated_once_per_point():
    heavy = w.hpl(x, 0, 1, 1, 0, 1)
    pts = [[r(k, 41)] for k in range(1, 40)]
    w.evaluate_batch([heavy], [x], pts[:2], digits=40)                       # warm caches

    def best(outs):                                   # best of 3: robust to other load on the machine
        times = []
        for _ in range(3):
            t0 = time.perf_counter()
            r = w.evaluate_batch(outs, [x], pts, digits=40)
            times.append(time.perf_counter() - t0)
        return min(times), r

    one, _ = best([heavy])
    four, res = best([heavy, heavy + 1, 2 * heavy, heavy ** 2])
    assert res.counts()["finite"] == 4 * len(pts)
    assert four < 2.0 * one + 0.05, (one, four)                               # not 4 times the work


def test_cancellation_returns_partial_results():
    pts = [[r(k, 7)] for k in range(1, 20001)]
    t0 = time.perf_counter()
    res = w.evaluate_batch([w.hpl(x, 0, 1, 1) * w.exp(x)], [x], pts, digits=30, time_limit=0.2)
    assert time.perf_counter() - t0 < 2
    c = res.counts()
    assert c["cancelled"] > 0 and c["finite"] > 0 and c["finite"] + c["cancelled"] == len(pts)
    st = res.status[:, 0]
    done = int((st == S["finite"]).sum())
    assert (st[:done] == S["finite"]).all() and (st[done:] == S["cancelled"]).all()   # in order


def test_compiled_status_codes_real_and_complex():
    f = codegen.compile([1 / (x - y), w.log(x), w.sqrt(x), w.piecewise([(1, w.lt(x, 0))], default=2)], [x, y])
    v, st = f(np.array([[1.0, 1.0], [2.0, 1.0], [-1.0, 0.0], [np.inf, 0.0], [np.nan, 0.0]]), status=True)
    assert st.tolist() == [[2, 0, 0, 0], [0, 0, 0, 0], [0, 1, 1, 0], [0, 2, 2, 0], [2, 2, 2, 2]]
    g = codegen.compile([w.log(u), w.floor(u)], [u], complex=True)
    v, st = g(np.array([[-1 + 0j], [1j], [0j]]), status=True)
    assert st.tolist() == [[0, 0], [0, 1], [2, 0]]                            # floor of non-real: NaN
    _, s1 = f(np.array([2.0, 1.0]), status=True)
    assert s1.tolist() == [0, 0, 0, 0]


def test_chunks_have_bounded_size_and_match_one_call(tmp_path):
    f = codegen.compile([w.sin(x) * y, 1 / x], [x, y], jacobian=True)
    pts = np.lib.format.open_memmap(tmp_path / "p.npy", mode="w+", dtype=np.float64, shape=(1000, 2))
    pts[:] = np.random.default_rng(1).uniform(-1, 1, (1000, 2))
    pts[17, 0] = 0.0
    full, jac, st = f(np.asarray(pts), status=True)
    seen = 0
    for lo, (vals, jc), s in f.chunks(pts, size=128):
        assert len(vals) <= 128 and lo == seen
        assert np.array_equal(vals, full[lo:lo + len(vals)]) and np.array_equal(s, st[lo:lo + len(vals)])
        seen += len(vals)
    assert seen == 1000 and st[17, 1] == S["nonfinite"]
