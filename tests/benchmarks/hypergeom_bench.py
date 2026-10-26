"""HG6 benchmarks of the hypergeometric fast path (HGE-1 §13: H-B01, H-B17).

    .venv/bin/python -m tests.benchmarks.hypergeom_bench            # H-B01, H-B01-U, H-B17: prints a table
    .venv/bin/python -m tests.benchmarks.hypergeom_bench --json out.json

H-B01: 2F1 at 10^4 random complex points with moderate parameters (fixed seed): uniform |z| < 3, near z = 1,
near e^(+-i pi/3), the unit circle, large |z| (10..10^6), on and next to the cut, and parameter sets with exact
integer differences (a - b, c - a - b in Z). Oracle: Arb (acb_hypgeom_2f1 with the exact integer-difference flags,
relative radius <= 1e-20, midpoint rounded to double). Metric: max relative error of every point the fast path
returns as ok (fast or Arb fallback); throughput of the whole corpus including fallbacks, single thread and
threaded, against Arb per point at 53 bits and mpmath (fp and mp at 15 digits) on a subset.

H-B01-U: Kummer U at 10^4 points of the same construction (fixed seed): moderate parameters (real, complex, integer
b), |z| uniform in bands 0..4, 4..10, 10..25 (the gap between the connection formula and the asymptotic series,
covered by Taylor transport of Kummer's equation and the reflection to -z), 25..60 and 60..10^4, 5% on the cut
z < 0. Metric: fallback rate per band, accuracy of the ok points against Arb, throughput.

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


U_BANDS = ((0.0, 4.0), (4.0, 10.0), (10.0, 25.0), (25.0, 60.0), (60.0, 1e4))


def corpus_u(n: int = 10_000, seed: int = SEED + 1):
    """(a, b, z) arrays of the H-B01-U corpus (deterministic): equal shares of the |z| bands U_BANDS (log-uniform in
    the last), uniform phase, 5% on the cut; parameters uniform in (-3, 3), a third complex, a third with integer b."""
    rng = np.random.default_rng(seed)
    band = rng.integers(0, len(U_BANDS), n)
    lo = np.array([U_BANDS[k][0] for k in band])
    hi = np.array([U_BANDS[k][1] for k in band])
    u = rng.uniform(0, 1, n)
    r = np.where(band == len(U_BANDS) - 1, np.maximum(lo, 1.0) * (hi / np.maximum(lo, 1.0)) ** u, lo + (hi - lo) * u)
    z = r * np.exp(1j * rng.uniform(-np.pi, np.pi, n))
    cut = rng.uniform(0, 1, n) < 0.05
    z[cut] = -r[cut] + 0j
    a = rng.uniform(-3, 3, n).astype(complex)
    b = rng.uniform(-3, 3, n).astype(complex)
    pk = rng.integers(0, 3, n)
    cx = pk == 1
    a[cx] += 1j * rng.uniform(-1, 1, cx.sum())
    b[cx] += 1j * rng.uniform(-1, 1, cx.sum())
    b[pk == 2] = np.round(b[pk == 2].real)
    return a, b, z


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


def h_b01_u(n: int = 10_000, tol: float = 1e-12, verbose: bool = True) -> dict:
    """Kummer U on the H-B01-U corpus: fallback rate per |z| band, accuracy and throughput."""
    a, b, z = corpus_u(n)
    ref = fast_reference("u", (a, b), z, digits=20, threads=None)
    valid = ref.status == 1
    out = {"points": n, "reference_valid": int(valid.sum())}
    times = []
    for _ in range(3):
        r = hyper_fast("u", (a, b), z, tol=tol, threads=1)
        times.append(r.seconds)
    rf = hyper_fast("u", (a, b), z, tol=tol, threads=1, fallback="flag")
    rt = hyper_fast("u", (a, b), z, tol=tol)
    ok = r.ok & valid
    fast = (rf.status == 0) & valid
    err_fast = rel_err(rf.values[fast], ref.values[fast])
    big = err_fast > 1e-14
    bands = {}
    az = np.abs(z)
    for lo, hi in U_BANDS:
        m = (az >= lo) & (az < hi)
        bands[f"{lo:g}..{hi:g}"] = {"points": int(m.sum()), "arb_fallback_fraction": float(np.mean(r.status[m] == 1)),
                                    "methods": hyper_fast("u", (a[m], b[m]), z[m], tol=tol, threads=1).method_counts()}
    out.update(
        max_rel_error=float(rel_err(r.values[ok], ref.values[ok]).max()),
        max_rel_error_fast_points=float(err_fast.max()),
        worst_actual_over_estimate=float(np.max(err_fast[big] / rf.relative_error[fast][big])) if big.any() else 0.0,
        status={k: int(v) for k, v in r.counts().items()},
        methods=r.method_counts(),
        arb_fallback_fraction=float(np.mean(r.status == 1)),
        bands=bands,
        throughput_1thread=n / min(times), throughput_threads=n / rt.seconds,
        throughput_flag_only_1thread=n / rf.seconds,
    )
    if verbose:
        print("H-B01-U (U, %d points, tol %g)" % (n, tol))
        for k_, v in out.items():
            print(f"  {k_}: {v}")
    return out


PFQ_SETS = (((0.25, 0.5, 0.375), (1.5, 1.75)), ((-0.625, 1.25, 0.1875), (0.5, 2.25)),
            ((0.5, 0.5, 0.5, 0.3125), (1.5, 1.375, 1.625)), ((1.0, 1.0, 1.0), (2.0, 2.0)),
            ((0.5, 0.75, 0.25, 1.125, 0.875), (1.5, 1.25, 2.5, 1.75)), ((0.25, 1.25, -0.5), (0.75, 3.0)))


def corpus_pfq(n: int = 120, seed: int = SEED + 2):
    """[(a, b, z)] of the H-B01-PFQ corpus (deterministic): q+1Fq (3F2, 4F3, 5F4; dyadic parameters, so the doubles
    are the exact rationals the certified planner gets; two sets with integer differences of upper parameters) at
    dyadic z (multiples of 1/64) outside the unit disk: |z| < 3, near z = 1 (0.05 <= |z - 1| <= 0.4), |z| up to 10^4,
    the cut z > 1, near e^(+-i pi/3)."""
    rng = np.random.default_rng(seed)
    out = []
    for k in range(n):
        a, b = PFQ_SETS[k % len(PFQ_SETS)]
        typ = (k // len(PFQ_SETS)) % 5
        if typ == 0:
            z = complex(*rng.uniform(-3, 3, 2))
        elif typ == 1:
            z = 1 + rng.uniform(0.05, 0.4) * np.exp(1j * rng.uniform(0, 2 * np.pi))
        elif typ == 2:
            z = 10 ** rng.uniform(0.5, 4) * np.exp(1j * rng.uniform(-np.pi, np.pi))
        elif typ == 3:
            z = complex(rng.uniform(1.05, 9), 0.0)
        else:
            z = np.exp(1j * np.pi / 3 * rng.choice([-1, 1])) * rng.uniform(0.95, 1.1)
        if abs(z) < 1:
            z = z / abs(z) * 1.05
        z = complex(round(z.real * 64) / 64, round(z.imag * 64) / 64)
        out.append((a, b, z))
    return out


def pfq_reference(a, b, z, digits: int = 20) -> complex:
    """The certified planner's value (hyper_eval) of q+1Fq at the exact binary parameters and argument."""
    from fractions import Fraction
    from wolfsymb import I, hyper_eval, hypergeometricPFQ, rational

    def ex(v):
        f = Fraction(v)
        return rational(f.numerator, f.denominator)
    zz = ex(z.real) + ex(z.imag) * I
    return complex(hyper_eval(hypergeometricPFQ([ex(x) for x in a], [ex(x) for x in b], zz), digits=digits).value)


def h_b01_pfq(n: int = 120, tol: float = 1e-12, verbose: bool = True) -> dict:
    """q+1Fq outside the unit disk on the H-B01-PFQ corpus: accuracy of the fast points against the certified
    planner, the estimate's honesty, statuses, routes, throughput (fast path only, then with the planner fallback)."""
    pts = corpus_pfq(n)
    ref = np.array([pfq_reference(a, b, z) for a, b, z in pts])
    vals = np.empty(n, complex)
    est = np.empty(n)
    st = np.empty(n, np.int8)
    meth = []
    secs = 0.0
    for i, (a, b, z) in enumerate(pts):
        r = hyper_fast("pfq", list(a) + list(b), np.array([z]), p=len(a), q=len(b), tol=tol, fallback="flag",
                       threads=1)
        vals[i], est[i], st[i] = r.values[0], r.relative_error[0], r.status[0]
        meth.append(r.method_names()[0])
        secs += r.seconds
    fast = st == 0
    err = rel_err(vals[fast], ref[fast])
    big = err > 1e-14
    out = {"points": n, "fast_fraction": float(fast.mean()),
           "max_rel_error_fast_points": float(err.max()) if fast.any() else 0.0,
           "median_rel_error_fast_points": float(np.median(err)) if fast.any() else 0.0,
           "worst_actual_over_estimate": float(np.max(err[big] / est[fast][big])) if big.any() else 0.0,
           "methods": {m: meth.count(m) for m in sorted(set(meth))},
           "flagged": int((st == 2).sum()), "us_per_point_single_calls": 1e6 * secs / n}
    # a plotting grid: one vectorised call per parameter set, 100 x 100 points of [-3, 3]^2 and |z| up to 300
    xs = np.linspace(-3, 3, 100)
    grid = xs[None, :] + 1j * xs[:, None]
    far = (np.geomspace(3, 300, 100)[None, :] * np.exp(1j * np.linspace(-np.pi, np.pi, 100))[:, None])
    for name, Z in (("grid_3", grid), ("grid_300", far)):
        rows = {}
        for a, b in PFQ_SETS:
            r = hyper_fast("pfq", list(a) + list(b), Z, p=len(a), q=len(b), tol=1e-10, threads=1)
            rows[f"{len(a)}F{len(b)} {a[:2]}"] = {"counts": {k: v for k, v in r.counts().items() if v},
                                                  "points_per_s": round(Z.size / r.seconds)}
        out[name] = rows
    if verbose:
        print("H-B01-PFQ (q+1Fq outside the disk, %d points, tol %g; reference: the certified planner)" % (n, tol))
        for k_, v in out.items():
            print(f"  {k_}: {v}")
    return out


def cost_cases():
    """(name, head, forced method, digits, anchor) of the planner cost-model calibration (gap 7): recurrences
    (forward and minimal, 30 .. 1000 steps), exact reductions, transport near z = 1 and beyond the disk (2F1 .. 5F4,
    1F1), Arb, the transformation graph, unit argument, the expansion at infinity."""
    from fractions import Fraction as R
    from wolfsymb import hypergeometric1F1, hypergeometric2F1, hypergeometricPFQ, hypergeometricU
    p32 = ([R(1, 3), R(1, 2), R(1, 4)], [R(3, 2), R(7, 4)])
    p43 = ([R(1, 3), R(1, 2), R(1, 4), R(1, 5)], [R(3, 2), R(7, 4), R(4, 3)])
    g = lambda z: hypergeometric2F1(R(1, 3), R(1, 2), R(5, 4), z)      # noqa: E731
    out = [("2F1 Euler anchor 80d", hypergeometric2F1(R(1, 3), R(-7, 3), R(-1, 4), R(1, 3)), "parameter_shifts", 80,
            None),
           ("2F1 c-10 reduction 41d", hypergeometric2F1(R(1, 3), R(1, 2), R(3, 4) - 10, R(1, 2)), "parameter_shifts",
            41, None),
           ("U a-shifts 50d", hypergeometricU(R(-7, 3), R(1, 2), R(5, 2)), "parameter_shifts", 50, None)]
    for n in (30, 100, 300, 1000):
        out.append((f"2F1 forward recurrence {n} steps", hypergeometric2F1(R(1, 3), R(1, 2), R(3, 4) - n, R(1, 2)),
                    "parameter_shifts", 30, None))
        out.append((f"2F1 minimal recurrence {n} steps", hypergeometric2F1(R(1, 3), R(1, 2), R(3, 4) + n, R(1, 10)),
                    "parameter_shifts", 30, (0, 0, -n)))
    for z in (R(1, 2), R(9, 10), R(99, 100), R(999, 1000), 2, 3j, -20):
        zz = z if not isinstance(z, complex) else int(z.imag) * __import__("wolfsymb").I
        out.append((f"2F1 transport z={z}", g(zz), "transport", 30, None))
        out.append((f"3F2 transport z={z}", hypergeometricPFQ(*p32, zz), "transport", 30, None))
    out += [("4F3 transport z=9/10", hypergeometricPFQ(*p43, R(9, 10)), "transport", 30, None),
            ("4F3 transport z=-3", hypergeometricPFQ(*p43, -3), "transport", 30, None),
            ("1F1 transport z=10", hypergeometric1F1(R(1, 3), R(1, 2), 10), "transport", 30, None),
            ("2F1 arb z=1/2", g(R(1, 2)), "arb_direct", 30, None),
            ("3F2 arb z=99/100", hypergeometricPFQ(*p32, R(99, 100)), "arb_direct", 30, None),
            ("3F2 unit argument z=999/1000", hypergeometricPFQ(*p32, R(999, 1000)), "unit_argument", 50, None),
            ("3F2 expansion at infinity z=57", hypergeometricPFQ(*p32, 57), "asymptotic", 30, None),
            ("2F1 transformation z=3+i", g(3 + __import__("wolfsymb").I), "transformation", 30, None)]
    return out


def clear_engine_caches():
    """Plans, transport matrices, expansion constants and shift step matrices (a cold evaluation in a warm process)."""
    from wolfsymb.hypergeom import continuation, planner, shifts
    planner.clear_plan_cache()
    continuation._CACHE.clear()
    planner._ASYM_CACHE.clear()
    shifts._STEP_CACHE.clear()


def h_cost(cases=None, repeat: int = 3, verbose: bool = True) -> dict:
    """Planner cost model against measurements: for each case the predicted execution cost (plan.estimated_cost),
    the measured execution (best of ``repeat`` cold runs) and planning times; ratios predicted / measured."""
    from wolfsymb import hyper_plan
    rows = []
    for name, F, method, digits, anchor in (cases or cost_cases()):
        te, tp = [], []
        for _ in range(repeat):
            clear_engine_caches()
            t0 = time.perf_counter()
            plan = hyper_plan(F, digits=digits, method=method, anchor=anchor)
            t1 = time.perf_counter()
            plan.execute(digits)
            te.append(time.perf_counter() - t1)
            tp.append(t1 - t0)
        pred, act = plan.estimated_cost, 1e6 * min(te)
        rows.append({"case": name, "method": plan.method, "predicted_us": round(pred, 1), "execute_us": round(act, 1),
                     "plan_us": round(1e6 * min(tp), 1), "ratio": round(pred / act, 3)})
        if verbose:
            print(f"  {name:36s} {plan.method:18s} predicted {pred / 1e3:9.2f} ms  measured {act / 1e3:9.2f} ms  "
                  f"ratio {pred / act:6.2f}  (planning {1e3 * min(tp):7.2f} ms)", flush=True)
    r = [x["ratio"] for x in rows]
    out = {"cases": rows, "max_ratio": max(r), "min_ratio": min(r),
           "within_2x": sum(0.5 <= x <= 2 for x in r) / len(r), "within_3x": sum(1 / 3 <= x <= 3 for x in r) / len(r)}
    if verbose:
        print(f"H-COST: ratio predicted/measured in [{out['min_ratio']:.2f}, {out['max_ratio']:.2f}], "
              f"{100 * out['within_2x']:.0f} % within 2x, {100 * out['within_3x']:.0f} % within 3x")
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
    res = {"H-B01": h_b01(args.n), "H-B01-U": h_b01_u(args.n), "H-B01-PFQ": h_b01_pfq(), "H-B17": h_b17(args.n),
           "H-COST": h_cost()}
    if args.json:
        with open(args.json, "w") as f:
            json.dump(res, f, indent=1, default=str)


if __name__ == "__main__":
    main()
