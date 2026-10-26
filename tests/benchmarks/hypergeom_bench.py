"""HG6 benchmarks of the hypergeometric fast path (HGE-1 §13: H-B01, H-B17).

    .venv/bin/python -m tests.benchmarks.hypergeom_bench            # H-B01 + H-B17, prints a table
    .venv/bin/python -m tests.benchmarks.hypergeom_bench --json out.json

H-B01: 2F1 at 10^4 random complex points with moderate parameters (fixed seed): uniform |z| < 3, near z = 1,
near e^(+-i pi/3), the unit circle, large |z| (10..10^6), on and next to the cut, and parameter sets with exact
integer differences (a - b, c - a - b in Z). Oracle: Arb (acb_hypgeom_2f1 with the exact integer-difference flags,
relative radius <= 1e-20, midpoint rounded to double). Metric: max relative error of every point the fast path
returns as ok (fast or Arb fallback); throughput of the whole corpus including fallbacks, single thread and
threaded, against Arb per point at 53 bits and mpmath (fp and mp at 15 digits) on a subset.

H-B17: 10,000 nearby evaluations (parameters and z perturbed around a centre) with cached plans: the fast path
(vectorised, per-point parameters), the FastPlanCache over expressions, and the certified planner with its plan
cache (hyper_eval_batch) on a subset.
"""

from __future__ import annotations

import argparse
import json
import math
import time

import numpy as np

from wolfsymb.hypergeom.fast import (FAST_METHODS, FAST_STATUS, FastPlanCache, fast_reference, hyper_fast)

SEED = 20261026


def corpus_2f1(n: int = 10_000, seed: int = SEED):
    """(a, b, c, z) arrays of the H-B01 corpus (deterministic)."""
    rng = np.random.default_rng(seed)

    def disk(m, r=1.0):
        rho = r * np.sqrt(rng.uniform(0, 1, m))
        th = rng.uniform(-np.pi, np.pi, m)
        return rho * np.exp(1j * th)

    kinds = rng.choice(6, size=n, p=[0.30, 0.15, 0.20, 0.10, 0.15, 0.10])
    z = np.empty(n, dtype=complex)
    for k in range(6):
        idx = np.flatnonzero(kinds == k)
        m = idx.size
        if k == 0:
            z[idx] = disk(m, 3.0)
        elif k == 1:
            z[idx] = 1 + disk(m, 0.1)
        elif k == 2:
            z[idx] = np.exp(1j * np.pi / 3 * rng.choice([-1, 1], m)) + disk(m, 0.05)
        elif k == 3:
            z[idx] = np.exp(1j * rng.uniform(-np.pi, np.pi, m))
        elif k == 4:
            z[idx] = 10 ** rng.uniform(1, 6, m) * np.exp(1j * rng.uniform(-np.pi, np.pi, m))
        else:
            x = 1 + 10 ** rng.uniform(-3, 1.7, m)
            side = rng.choice([0.0, 1e-10, -1e-10], m)
            z[idx] = x + 1j * side
    pk = rng.choice(3, size=n, p=[0.4, 0.3, 0.3])
    a = rng.uniform(-3, 3, n).astype(complex)
    b = rng.uniform(-3, 3, n).astype(complex)
    c = rng.uniform(-3, 3, n).astype(complex)
    cx = pk == 1
    a[cx] += 1j * rng.uniform(-1, 1, cx.sum())
    b[cx] += 1j * rng.uniform(-1, 1, cx.sum())
    c[cx] += 1j * rng.uniform(-1, 1, cx.sum())
    deg = np.flatnonzero(pk == 2)
    # exact integer differences: dyadic parameters (exact in binary), a - b and/or c - a - b integers
    a[deg] = rng.integers(-40, 40, deg.size) / 16 + 1 / 32
    mode = rng.choice(3, deg.size)
    kb = rng.integers(-3, 4, deg.size)
    kc = rng.integers(-3, 4, deg.size)
    b[deg] = np.where(mode != 1, a[deg] + kb, rng.integers(-40, 40, deg.size) / 16 + 3 / 64)
    c[deg] = np.where(mode != 0, a[deg] + b[deg] + kc, rng.integers(-40, 40, deg.size) / 16 + 5 / 64)
    return a, b, c, z


def rel_err(v, ref):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.abs(v - ref) / np.abs(ref)


def h_b01(n: int = 10_000, tol: float = 1e-12, verbose: bool = True) -> dict:
    a, b, c, z = corpus_2f1(n)
    t0 = time.perf_counter()
    ref = fast_reference("2f1", (a, b, c), z, digits=20, threads=None)
    t_ref = time.perf_counter() - t0
    valid = ref.status == 1
    out = {"points": n, "reference_valid": int(valid.sum()), "reference_seconds": t_ref}
    best = {}
    for label, threads in (("1 thread", 1), ("threads", None)):
        times = []
        for _ in range(3):
            r = hyper_fast("2f1", (a, b, c), z, tol=tol, threads=threads)
            times.append(r.seconds)
        best[label] = (min(times), r)
    t1, r = best["1 thread"]
    tt, _ = best["threads"]
    ok = r.ok & valid
    err = rel_err(r.values[ok], ref.values[ok])
    est = r.relative_error[ok]
    fast = (r.status == 0) & valid
    under = rel_err(r.values[fast], ref.values[fast]) / np.maximum(r.relative_error[fast], 1e-300)
    out.update(
        max_rel_error=float(err.max()), median_rel_error=float(np.median(err)),
        max_rel_error_fast_points=float(rel_err(r.values[fast], ref.values[fast]).max()),
        worst_actual_over_estimate=float(np.nanmax(under)),
        status={k: int(v) for k, v in r.counts().items()},
        methods=r.method_counts(),
        status_mismatch=int(np.count_nonzero((ref.status != 1) & (r.status <= 1))),
        throughput_1thread=n / t1, throughput_threads=n / tt,
        fast_only_fraction=float(np.mean(r.status == 0)),
        arb_fallback_fraction=float(np.mean(r.status == 1)),
        max_estimate=float(est.max()),
    )
    # flag-only throughput (no Arb), and Arb per point at 53 bits
    rf = hyper_fast("2f1", (a, b, c), z, tol=tol, threads=1, fallback="flag")
    out["throughput_flag_only_1thread"] = n / rf.seconds
    m = min(n, 4000)
    ra = hyper_fast("2f1", (a[:m], b[:m], c[:m]), z[:m], tol=2.0 ** -53, threads=1, fallback="reference")
    out["arb_per_point_53bit_1thread"] = m / ra.seconds
    # plotting: fixed parameters on a 316 x 316 grid
    xs = np.linspace(-3, 3, 316)
    Z = xs[None, :] + 1j * xs[:, None]
    rg = hyper_fast("2f1", (1 / 3, 0.5, 1.25 + 0.5j), Z, tol=tol, threads=1)
    rgt = hyper_fast("2f1", (1 / 3, 0.5, 1.25 + 0.5j), Z, tol=tol)
    out["grid_points"] = int(Z.size)
    out["grid_throughput_1thread"] = Z.size / rg.seconds
    out["grid_throughput_threads"] = Z.size / rgt.seconds
    out["grid_status"] = rg.counts()
    # mpmath comparators on a subset
    try:
        import mpmath
        k = 400
        t0 = time.perf_counter()
        fpv = []
        for i in range(k):
            try:
                zz = complex(z[i])
                if zz.imag == 0 and zz.real > 1:
                    zz = complex(zz.real, -1e-300)       # the principal value from below
                fpv.append(complex(mpmath.fp.hyp2f1(complex(a[i]), complex(b[i]), complex(c[i]), zz)))
            except Exception:  # noqa: BLE001
                fpv.append(complex("nan"))
        out["mpmath_fp_throughput"] = k / (time.perf_counter() - t0)
        fe = rel_err(np.array(fpv), ref.values[:k])[valid[:k]]
        out["mpmath_fp_max_rel_error"] = float(np.nanmax(fe))
        out["mpmath_fp_failures"] = int(np.count_nonzero(~np.isfinite(fe)) + np.count_nonzero(fe > 1e-12))
        t0 = time.perf_counter()
        with mpmath.workdps(15):
            for i in range(k):
                zz = z[i]
                if zz.imag == 0 and zz.real > 1:
                    zz = complex(zz.real, -1e-300)
                try:
                    mpmath.hyp2f1(complex(a[i]), complex(b[i]), complex(c[i]), complex(zz))
                except Exception:  # noqa: BLE001
                    pass
        out["mpmath_mp15_throughput"] = k / (time.perf_counter() - t0)
    except ImportError:
        pass
    try:
        import scipy  # noqa: F401
        out["scipy"] = "installed (not measured)"
    except ImportError:
        out["scipy"] = "not installed"
    if verbose:
        print("H-B01 (2F1, %d points, tol %g)" % (n, tol))
        for k_, v in out.items():
            print(f"  {k_}: {v}")
    return out


def h_b17(n: int = 10_000, verbose: bool = True) -> dict:
    """10,000 nearby evaluations with cached plans."""
    from wolfsymb import api
    from wolfsymb.hypergeom import hyper_eval_batch
    rng = np.random.default_rng(SEED + 17)
    a = 1 / 3 + 1e-3 * rng.standard_normal(n)
    b = 0.5 + 1e-3 * rng.standard_normal(n)
    c = 1.25 + 1e-3 * rng.standard_normal(n)
    z = (0.6 + 0.7j) + 0.01 * (rng.standard_normal(n) + 1j * rng.standard_normal(n))
    out = {"points": n}
    r = hyper_fast("2f1", (a, b, c), z, threads=1)
    out["fast_vectorised_1thread"] = n / r.seconds
    out["fast_status"] = r.counts()
    # expressions with exact (binary) numbers, through the plan cache
    m = 2000
    exprs = [api.hypergeometric2F1(api.rational(*float(a[i]).as_integer_ratio()),
                                   api.rational(*float(b[i]).as_integer_ratio()),
                                   api.rational(*float(c[i]).as_integer_ratio()),
                                   api.rational(*float(z[i].real).as_integer_ratio())
                                   + api.I * api.rational(*float(z[i].imag).as_integer_ratio())) for i in range(m)]
    cache = FastPlanCache()
    t0 = time.perf_counter()
    cache.evaluate(exprs, threads=1)
    out["plan_cache_exprs_per_s"] = m / (time.perf_counter() - t0)
    k = 300
    t0 = time.perf_counter()
    hyper_eval_batch(exprs[:k], digits=15)
    out["certified_planner_cached_per_s"] = k / (time.perf_counter() - t0)
    if verbose:
        print("H-B17 (%d nearby 2F1 evaluations)" % n)
        for k_, v in out.items():
            print(f"  {k_}: {v}")
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--json")
    ap.add_argument("--n", type=int, default=10_000)
    args = ap.parse_args(argv)
    res = {"H-B01": h_b01(args.n), "H-B17": h_b17(args.n)}
    if args.json:
        with open(args.json, "w") as f:
            json.dump(res, f, indent=1, default=str)


if __name__ == "__main__":
    main()
