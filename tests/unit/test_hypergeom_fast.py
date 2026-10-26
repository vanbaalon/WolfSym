"""HG6: the fast double-precision path of the hypergeometric heads (wolfsymb.hypergeom.fast, cpp/hypergeom/fast.cpp).

H-B01 on a reduced corpus (the full 10^4-point run with timings: tests/benchmarks/hypergeom_bench.py): every
value returned as ok agrees with Arb to 1e-12, the error estimate of fast points is not optimistic, statuses agree
with Arb's; branch conventions; statuses for poles / unsupported regions; the evaluate_batch adapter."""

import math

import numpy as np
import pytest

from wolfsymb import api, evaluate_batch, hypergeometric2F1, hypergeometricU, rational, symbols
from wolfsymb.hypergeom.fast import (FAST_METHODS, FAST_STATUS, FastPlanCache, fast_evaluate_batch, fast_head,
                                     fast_reference, hyp0f1_fast, hyp1f1_fast, hyp2f1_fast, hyper_fast,
                                     hyper_fast_eval, hyper_fast_function, hyppfq_fast, hypu_fast)
from tests.benchmarks.hypergeom_bench import corpus_2f1, corpus_pfq, corpus_u, pfq_reference

z, a = symbols("z a")


def rel(v, ref):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.abs(v - ref) / np.abs(ref)


@pytest.fixture(scope="module")
def corpus():
    A, B, C, Z = corpus_2f1(3000)
    ref = fast_reference("2f1", (A, B, C), Z, digits=20)
    return A, B, C, Z, ref


def test_h_b01_accuracy_and_statuses(corpus):
    A, B, C, Z, ref = corpus
    assert np.all(ref.status == 1)
    r = hyper_fast("2f1", (A, B, C), Z, tol=1e-12)
    assert np.all(r.ok)
    assert rel(r.values, ref.values).max() < 1e-12
    # the routes are all exercised
    used = set(r.method_counts())
    assert {"direct", "pfaff", "one_minus_z", "inv_z", "inv_one_minus_z", "one_minus_inv_z", "ode"} <= used
    assert r.counts()["arb"] < 0.1 * len(r)


def test_error_estimate_is_not_optimistic(corpus):
    A, B, C, Z, ref = corpus
    r = hyper_fast("2f1", (A, B, C), Z, tol=1e-12, fallback="flag")
    fast = r.status == 0
    err = rel(r.values[fast], ref.values[fast])
    est = r.relative_error[fast]
    big = err > 1e-14            # below that the reference's own double rounding dominates
    assert np.all(err <= 1e-12)
    assert np.all(err[big] <= 1.5 * est[big])
    # flagged points really are the doubtful ones, and are left flagged without the fallback
    assert set(np.unique(r.status)) <= {0, 2}


def test_threads_give_identical_results(corpus):
    A, B, C, Z, _ = corpus
    r1 = hyper_fast("2f1", (A, B, C), Z, threads=1)
    r4 = hyper_fast("2f1", (A, B, C), Z, threads=4)
    assert np.array_equal(r1.values, r4.values) and np.array_equal(r1.status, r4.status)


@pytest.mark.parametrize("method", ["direct", "pfaff", "one_minus_z", "inv_z", "inv_one_minus_z",
                                    "one_minus_inv_z", "ode"])
def test_each_route_agrees_where_it_converges(method):
    zs = np.array([0.3 + 0.2j, -0.8 + 0.1j, 0.95 + 0.01j, 1.05 + 0.02j, 2.0, 2 - 0.1j, 3 + 4j, 0.5 + 0.866j,
                   1e4 + 3j, -50.0])
    for p in [(1 / 3, 0.5, 1.25), (0.3 + 0.2j, -1.7, 2.4 - 0.5j)]:
        ref = fast_reference("2f1", p, zs)
        r = hyp2f1_fast(*p, zs, method=method, fallback="flag")
        good = r.status == 0
        assert good.any()
        assert rel(r.values[good], ref.values[good]).max() < 1e-12


def test_principal_branch_on_the_cut_and_golden_closed_form():
    # 2F1(1, 1; 2; z) = -log(1 - z)/z, continuous from below on z > 1
    xs = np.array([1.5, 2.0, 7.0, 1e3])
    r = hyp2f1_fast(1, 1, 2, xs)
    assert np.allclose(r.values, -np.log(1 - (xs - 1e-300j)) / xs, rtol=1e-13)
    assert np.all(r.values.imag < 0) or np.all(r.values.imag > 0)
    below = hyp2f1_fast(1, 1, 2, xs - 1e-9j).values
    assert np.allclose(r.values, below, rtol=1e-7)
    g = np.linspace(-3, 3, 41)
    Z = g[None, :] + 1j * g[:, None]
    Z = Z[np.abs(Z - 1) > 1e-6]
    rr = hyp2f1_fast(1, 1, 2, Z)
    with np.errstate(divide="ignore", invalid="ignore"):
        exact = np.where(Z == 0, 1, -np.log(1 - Z) / Z)
    assert rel(rr.values, exact).max() < 1e-12
    # U: cut z <= 0, continuous from above
    u = hypu_fast(1 / 3, 0.5, np.array([-2.0, -2.0 + 1e-9j]))
    assert abs(u.values[0] - u.values[1]) < 1e-7 * abs(u.values[0])


def test_statuses_for_poles_and_unsupported_points():
    r = hyp2f1_fast(1, 2, -2, np.array([0.5, 0.0]))
    assert [FAST_STATUS[s] for s in r.status] == ["nonfinite", "nonfinite"]
    reg = hyp2f1_fast(1, 2, -2, np.array([0.5]), regularized=True)
    assert FAST_STATUS[reg.status[0]] == "arb" and math.isfinite(abs(reg.values[0]))
    gauss = hyp2f1_fast(0.25, 0.5, 2.0, np.array([1.0]))          # Gauss's sum, Re(c - a - b) > 0
    assert FAST_STATUS[gauss.status[0]] == "arb"
    assert FAST_STATUS[hyp2f1_fast(1, 1, 1.5, np.array([1.0])).status[0]] == "nonfinite"
    p32 = hyppfq_fast([0.5, 0.25, 1 / 3], [1.5, 1.75], np.array([2.0, 0.5]))   # 3F2 beyond the disk: ODE route
    assert [FAST_STATUS[s] for s in p32.status] == ["fast", "fast"] and FAST_METHODS[p32.method[0]] == "inv_z"
    div = hyppfq_fast([0.5, 0.25, 1 / 3], [1.5], np.array([0.1]))
    assert FAST_STATUS[div.status[0]] == "unsupported"
    term = hyppfq_fast([-3, 0.25, 1 / 3], [1.5], np.array([7.0]))    # terminating 3F1: a polynomial
    assert FAST_STATUS[term.status[0]] == "fast" and FAST_METHODS[term.method[0]] == "terminating"
    masked = hyp2f1_fast(1, 2, -2, np.array([0.5, 0.25]), fallback="flag").masked()
    assert np.isnan(masked).all()


@pytest.mark.parametrize("kind,params,extra", [
    ("1f1", (0.3 - 0.4j, 1.7), {}), ("1f1", (-1.2, 0.6 + 0.3j), {"regularized": True}),
    ("u", (1 / 3, 0.5), {}), ("u", (-2, 0.7), {}), ("0f1", (1.3,), {}), ("0f1", (-0.4 + 0.2j,), {"regularized": True}),
    ("pfq", (0.5, 0.25, 1 / 3, 1.5, 1.75), {"p": 3, "q": 2}), ("pfq", (0.5, 1.5, 2.25), {"p": 1, "q": 2}),
])
def test_other_kinds_against_arb(kind, params, extra):
    rng = np.random.default_rng(7)
    zz = np.concatenate([rng.uniform(-5, 5, 150) + 1j * rng.uniform(-5, 5, 150),
                         10 ** rng.uniform(0, 3, 100) * np.exp(1j * rng.uniform(-np.pi, np.pi, 100)),
                         rng.uniform(-60, 60, 50) + 0j])
    if kind == "pfq" and extra["p"] == 3:
        zz = zz / np.maximum(1, np.abs(zz)) * 0.95
    ref = fast_reference(kind, params, zz, digits=20, **extra)
    r = hyper_fast(kind, params, zz, **extra)
    rf = hyper_fast(kind, params, zz, fallback="flag", **extra)
    v = ref.status == 1
    ok = r.ok & v
    assert ok.sum() > 0.9 * len(zz)
    assert rel(r.values[ok], ref.values[ok]).max() < 1e-12
    fast = (rf.status == 0) & v
    err = rel(rf.values[fast], ref.values[fast])
    big = err > 1e-14
    assert np.all(err[big] <= 1.5 * rf.relative_error[fast][big])


def test_broadcast_parameters_and_shapes():
    Z = np.linspace(-0.9, 0.9, 12).reshape(3, 4) + 0.1j
    r = hyp2f1_fast(1 / 3, np.linspace(0.1, 0.5, 4), 1.25, Z)
    assert r.values.shape == (3, 4) and r.status.shape == (3, 4)
    for j, b in enumerate(np.linspace(0.1, 0.5, 4)):
        assert np.allclose(r.values[:, j], hyp2f1_fast(1 / 3, b, 1.25, Z[:, j]).values, rtol=1e-14)
    assert hyp2f1_fast(1, 1, 2, 0.5).values.shape == ()
    assert hyp0f1_fast(1.5, []).values.shape == (0,)
    with pytest.raises(ValueError):
        hyper_fast("2f1", (1, 2), 0.5)
    with pytest.raises(ValueError):
        hyper_fast("u", (1, 2), 0.5, regularized=True)


def test_heads_and_cached_plans():
    F = hypergeometric2F1(rational(1, 3), rational(1, 2), rational(5, 4), z)
    kind, p, q, vals, zexpr, reg = fast_head(F)
    assert (kind, p, q, reg) == ("2f1", 2, 1, False) and zexpr == z
    assert fast_head(api.sin(z)) is None and fast_head(hypergeometric2F1(a, 1, 2, z)) is None
    r = hyper_fast_eval(F, np.array([0.1, 0.2]))
    assert np.allclose(r.values, [complex(api.evaluate(api.substitute(F, {z: t}), backend="arb", digits=20))
                                  for t in (rational(1, 10), rational(1, 5))], rtol=1e-14)
    f = hyper_fast_function(F)
    assert f.kind == "2f1" and abs(f(0.3).values - r.values[0]) > 0
    cache = FastPlanCache()
    exprs = [hypergeometric2F1(rational(1, 3), rational(1, 2), rational(5, 4), rational(k, 10)) for k in range(5)]
    out = cache.evaluate(exprs + exprs)
    assert cache.hits == 5 and cache.misses == 5
    assert np.allclose(out.values[:5], out.values[5:])


def test_fast_evaluate_batch_matches_the_certified_batch():
    outs = [hypergeometric2F1(rational(1, 3), rational(1, 2), rational(5, 4), z),
            hypergeometric2F1(a, rational(1, 2), rational(5, 4), z),
            hypergeometricU(rational(1, 3), rational(1, 2), z), hypergeometric2F1(1, 2, -2, z)]
    pts = [[0.5, 0.25], [2.0, 0.3], [-3 + 1j, -1.0], [1.0, 0.5], [0, 0.1]]
    fb = fast_evaluate_batch(outs, [z, a], pts, digits=12)
    rb = evaluate_batch(outs, [z, a], pts, digits=15)
    assert fb.shape == rb.shape
    for i in range(len(pts)):
        for j in range(len(outs)):
            assert fb.status_name(i, j) == rb.status_name(i, j)
            if rb.status_name(i, j) == "finite":
                assert abs(fb.values[i, j] - rb.values[i, j]) <= 1e-12 * abs(rb.values[i, j])
                assert fb.radius[i, j] <= 1e-12 * abs(rb.values[i, j])
    assert fb.certified[3, 0] and not fb.certified[0, 0]      # Arb at z = 1, estimate elsewhere
    assert fast_evaluate_batch([api.sin(z)], [z], [[0.1]]) is None
    assert fast_evaluate_batch(outs[:1], [z], [[0.1]], digits=20) is None


# ---------------------------------------------------------------- U between the connection and asymptotic regions

@pytest.fixture(scope="module")
def corpus_kummer_u():
    A, B, Z = corpus_u(3000)
    ref = fast_reference("u", (A, B), Z, digits=20)
    return A, B, Z, ref


def test_u_gap_is_covered_by_transport_and_reflection(corpus_kummer_u):
    A, B, Z, ref = corpus_kummer_u
    assert np.all(ref.status == 1)
    r = hyper_fast("u", (A, B), Z, tol=1e-12, threads=1)
    assert np.all(r.ok) and rel(r.values, ref.values).max() < 1e-12
    gap = (np.abs(Z) > 4) & (np.abs(Z) < 25)
    assert np.mean(r.status[gap] == 1) < 0.2          # was ~97% Arb before the Kummer transport
    assert np.mean(r.status == 1) < 0.1
    used = r.method_counts()
    assert used.get("ode", 0) > 0.15 * len(r) and used.get("connection", 0) > 0
    right = gap & (Z.real >= 0)                         # the inward route alone covers the right half-plane
    assert np.mean(r.status[right] == 0) > 0.99


def test_u_error_estimate_is_not_optimistic(corpus_kummer_u):
    A, B, Z, ref = corpus_kummer_u
    r = hyper_fast("u", (A, B), Z, tol=1e-12, fallback="flag", threads=1)
    fast = r.status == 0
    err = rel(r.values[fast], ref.values[fast])
    est = r.relative_error[fast]
    big = err > 1e-14
    assert np.all(err <= 1e-12)
    assert np.all(err[big] <= 1.5 * est[big])
    # the routes new to the gap are individually honest too
    for name in ("ode", "connection"):
        m = r.method_names()[fast] == name
        assert m.any() and np.all(err[m & big] <= est[m & big])


@pytest.mark.parametrize("params", [(1 / 3, 0.5), (2.4, -1.7), (0.7, 2.0), (1.0015357024953444, 0.0),
                                    (2.0090280296223511, -2.0), (-1.3 + 0.4j, 0.6 - 0.2j), (-2.5, 1.25)])
def test_u_rays_through_the_gap(params):
    # every direction (both sides of the imaginary axis, the cut from above) on |z| from 4.5 to 24
    r_, th = np.meshgrid(np.linspace(4.5, 24, 12), np.linspace(-np.pi, np.pi, 24, endpoint=False))
    zz = (r_ * np.exp(1j * th)).ravel()
    zz = np.concatenate([zz, -np.linspace(4.5, 24, 6) + 0j])
    ref = fast_reference("u", params, zz, digits=20)
    rf = hypu_fast(*params, zz, fallback="flag", threads=1)
    fast = rf.status == 0
    assert fast.mean() > 0.6
    err = rel(rf.values[fast], ref.values[fast])
    big = err > 1e-14
    assert err.max() < 1e-12 and np.all(err[big] <= 1.5 * rf.relative_error[fast][big])
    # per-point parameters take the Lanczos Gamma route: the same values within the estimates
    rp = hyper_fast("u", (np.full(zz.shape, params[0]), np.full(zz.shape, params[1])), zz, fallback="flag",
                    threads=1)
    fp = rp.status == 0
    e2 = rel(rp.values[fp], ref.values[fp])
    assert e2.max() < 1e-12 and np.all(e2[e2 > 1e-14] <= 1.5 * rp.relative_error[fp][e2 > 1e-14])


def test_u_cut_and_threads():
    xs = -np.array([4.5, 7.0, 12.0, 20.0])
    for params in [(1 / 3, 0.5), (0.7, 2.0), (1.5, -1.0)]:
        on = hypu_fast(*params, xs + 0j).values
        above = hypu_fast(*params, xs + 1e-9j).values
        assert np.allclose(on, above, rtol=1e-7)
        assert np.allclose(on, fast_reference("u", params, xs + 0j).values, rtol=1e-12)
    A, B, Z = corpus_u(2000)
    r1 = hyper_fast("u", (A, B), Z, threads=1)
    r4 = hyper_fast("u", (A, B), Z, threads=4)
    assert np.array_equal(r1.values, r4.values) and np.array_equal(r1.status, r4.status)


def test_pfq_outside_the_disk_against_the_certified_planner():
    """Gap 1 (H-B01-PFQ, reduced): q+1Fq at |z| >= 1 by the expansion at infinity and ODE transport agrees with the
    certified planner (hyper_eval, 20 digits) to 1e-12 at every fast point; estimates are not optimistic."""
    pts = corpus_pfq(48)
    n_fast = 0
    routes = set()
    for a, b, zz in pts:
        r = hyper_fast("pfq", list(a) + list(b), np.array([zz]), p=len(a), q=len(b), fallback="flag")
        ref = pfq_reference(a, b, zz)
        if r.status[0] == 0:
            n_fast += 1
            err = abs(r.values[0] - ref) / abs(ref)
            assert err < 1e-12
            assert err < 1e-14 or err <= 1.5 * r.relative_error[0]
            routes.add(FAST_METHODS[r.method[0]])
        else:
            assert FAST_STATUS[r.status[0]] == "inexact" and math.isfinite(r.error[0])
    assert n_fast >= 0.9 * len(pts) and routes == {"inv_z", "ode"}


def test_pfq_plane_cut_and_planner_fallback():
    a, b = [1 / 3, 0.5, 0.25], [1.5, 1.75]
    xs = np.linspace(-3, 3, 60)
    grid = xs[None, :] + 1j * xs[:, None]
    r = hyper_fast("pfq", a + b, grid, p=3, q=2, tol=1e-10)
    assert r.ok.all()                                         # the whole plane is filled
    # the cut z > 1: continuous from below
    xcut = np.array([1.5, 3.0, 40.0])
    on = hyper_fast("pfq", a + b, xcut + 0j, p=3, q=2).values
    below = hyper_fast("pfq", a + b, xcut - 1e-9j, p=3, q=2).values
    assert np.allclose(on, below, rtol=1e-7) and np.all(on.imag != 0)
    # integer differences of upper parameters (no expansion at infinity): ODE; far points with a large estimate are
    # recomputed by the certified planner (status arb, method planner) unless there are too many of them
    far = np.array([-644.953125 - 1678.5625j, 191.515625 + 13.125j, 1.0])
    rf = hyper_fast("pfq", [1, 1, 1, 2, 2], far, p=3, q=2, fallback="flag")
    assert FAST_STATUS[rf.status[0]] == "inexact"
    rp = hyper_fast("pfq", [1, 1, 1, 2, 2], far, p=3, q=2)
    assert [FAST_STATUS[s] for s in rp.status] == ["arb", "arb", "arb"]
    assert [FAST_METHODS[m] for m in rp.method] == ["planner", "planner", "planner"]
    assert abs(rp.values[2] - math.pi ** 2 / 6) < 1e-14         # 3F2(1, 1, 1; 2, 2; 1) = zeta(2)
    assert abs(rp.values[0] - rf.values[0]) < 1e-12 * abs(rp.values[0])
    rn = hyper_fast("pfq", [1, 1, 1, 2, 2], far, p=3, q=2, certified_limit=1)
    assert FAST_STATUS[rn.status[0]] == "inexact"
