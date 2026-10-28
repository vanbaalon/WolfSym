#!/usr/bin/env python
"""Differential fuzz for ``limit`` (core plan wave 7, W7-6): WolfSymb must never return a wrong limit.

One command:   .venv/bin/python tests/differential/limits_fuzz/run.py                  (seed 1, 4000 cases, 3 workers)
               .venv/bin/python tests/differential/limits_fuzz/run.py --seed 7 --n 500 --workers 2
Seeds >= 3 also draw complex leaves (I x, log(-x), (-x)^(1/2), (-1)^x).

Resources: each limit call runs under a 2 s kernel time budget (``api.time_limit``) and SIGALRM; a worker is killed
when it holds a case 15 s or its resident memory passes 1.5 GB (the parent polls RSS every 0.1 s: macOS does not
enforce RLIMIT_AS / RLIMIT_DATA); such cases are reported as `timeout` / `resource` with the phase (limit or check).

Cases are random compositions of rational functions, powers (constant and variable exponents), exp, log, sqrt,
sin, cos, atan, tanh, sinh, plus templates that make indeterminate forms (differences and quotients of growing
terms, g(x + 1) - g(x), g^h, exp(A)^(1/x)/x, log g / log h) at +oo, -oo, 0+, 0-, 0 (two-sided) and finite points.

Every decided answer is checked numerically with certified Arb enclosures (``api.evaluate(backend="arb")``,
adaptive precision; a ball that is not tight is discarded, never trusted) along x_k -> point
(e^2 .. e^138 at infinity, e^-5 .. e^-138 from a finite point; both sides for two-sided limits):

  ok            the claimed value is approached (error below 1e-6 relative, or decreasing and below 5e-2);
  suspect       the samples contradict the claim: they settle on another finite value (three samples agree to
                1e-9), or they grow while a finite value is claimed, or they have the wrong sign/size for an
                infinite claim. Every suspect is then examined by hand / against Mathematica's Limit; the
                report counts the confirmed ones as `wrong`.
  inconclusive  too few certified samples or slow (log-scale) convergence.

Unknown answers are counted separately. Output: ``results-<seed>.json`` (every case) and a summary on stdout.
"""
from __future__ import annotations

import argparse
import collections
import json
import multiprocessing as mp
import os
import random
import signal
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))

# ------------------------------------------------------------------------------------------------ generator

LEAVES = ["x", "x", "x", "x^2", "sqrt(x)", "1/x", "2", "3", "1/2", "-1", "x + 1", "x - 1", "2*x", "x^3"]
CONSTS = ["2", "3", "-1", "1/2", "-2", "1/3", "5"]
POWC = ["2", "3", "-1", "-2", "1/2", "1/3", "-1/2", "3/2"]
UNARY = ["exp", "log", "sqrt", "sin", "cos", "atan", "tanh", "sinh", "exp", "log"]
COMPLEX = [False]   # seeds >= 3 also draw complex leaves (I x, log(-x), ...): branch cuts and complex oscillation


def gen(r: random.Random, d: int, shift: str | None = None) -> str:
    """Random expression of depth <= d; ``shift`` (a finite point a) makes some leaves vanish there (x - a)."""
    if d <= 0 or r.random() < 0.18:
        if shift is not None and r.random() < 0.5:
            return f"(x - ({shift}))" if r.random() < 0.7 else f"(x - ({shift}))^({r.choice(['2', '3', '1/2'])})"
        if COMPLEX[0] and r.random() < 0.08:
            return r.choice(["I*x", "x + I", "log(-x)", "(-x)^(1/2)", "I*log(x)", "(-1)^x"])
        return r.choice(LEAVES)
    k = r.random()
    a = gen(r, d - 1, shift)
    if k < 0.12:
        return f"({a}) + ({gen(r, d - 1, shift)})"
    if k < 0.22:
        return f"({a}) - ({gen(r, d - 1, shift)})"
    if k < 0.34:
        return f"({a})*({gen(r, d - 1, shift)})"
    if k < 0.46:
        return f"({a})/({gen(r, d - 1, shift)})"
    if k < 0.56:
        return f"({a})^({r.choice(POWC)})"
    if k < 0.62:
        return f"({r.choice(CONSTS)})*({a})"
    if k < 0.66:
        b = gen(r, max(d - 2, 0), shift)
        return r.choice([f"({a})^(1/x)", f"(1 + 1/({a}))^({b})", f"x^({a})", f"({a})^({b})"])
    return f"{r.choice(UNARY)}({a})"


def template(r: random.Random, point: str) -> str:
    """Indeterminate forms more likely to expose a wrong limit than a plain random composition."""
    shift = None if point in ("oo", "-oo", "0") else point
    d = r.choice([1, 2, 2, 3])
    g, h = gen(r, d, shift), gen(r, d, shift)
    t = r.randrange(14)
    if t == 0:
        return f"({g}) - ({h})"
    if t == 1:
        return f"({g})/({h})"
    if t == 2 and point in ("oo", "-oo"):
        g1 = gen(r, d, None)
        return f"({g1.replace('x', '(x + 1)')}) - ({g1})"
    if t == 3:
        return f"({g})^({h})"
    if t == 4 and point in ("oo", "-oo"):
        a = r.choice(["x*log(x + 1) - x", "log(x + 1)*(x + 1/2)", "x*log(x)", "x*log(x + 2) - 2*x", "x^2*log(x)",
                      "x*log(1 + 1/x)", f"x*log({gen(r, 1, None)})", "x*log(x)^2", "sqrt(x)*log(x) + x"])
        return r.choice([f"exp({a})^(1/x)/x", f"exp({a})^(1/x)", f"exp({a})^(1/x^2)", f"log(exp({a}))/x",
                         f"exp({a})^(1/x)/({gen(r, 1, None)})", f"(exp({a})*({gen(r, 1, None)}))^(1/x)"])
    if t == 5:
        return f"log({g})/log({h})"
    if t == 6:
        return f"({g})*({h})"
    if t == 7 and point in ("oo", "-oo"):
        return f"x*(({g.replace('x', '(x + 1/x)')}) - ({g}))"
    if t == 8:
        return f"(1 + ({g}))^(1/({h}))"
    if t == 9:
        return f"exp({g})/exp({h})"
    if t == 10:
        return f"({g})^(1/x)"
    if t == 11:
        return f"{r.choice(UNARY)}({g}) - {r.choice(UNARY)}({h})"
    return gen(r, d + 1, shift)


POINTS = [("oo", "both"), ("oo", "both"), ("oo", "both"), ("-oo", "both"), ("0", "+"), ("0", "-"), ("0", "both"),
          ("1", "both"), ("2", "+"), ("-1", "-"), ("1/2", "both"), ("0", "+")]


def make_cases(seed: int, n: int):
    r = random.Random(seed)
    COMPLEX[0] = seed >= 3
    out = []
    while len(out) < n:
        pt, side = r.choice(POINTS)
        f = template(r, pt) if r.random() < 0.75 else gen(r, r.choice([2, 3]), None if pt in ("oo", "-oo") else pt)
        if "x" not in f or len(f) > 160:
            continue
        out.append({"id": f"s{seed}-{len(out)}", "f": f, "point": pt, "side": side})
    return out


# ------------------------------------------------------------------------------------------------ numerics


# e^c ~ 10^1 .. 10^60. Not integers: a phase exp(2 pi i log x) is 1 at every x = e^n, which made a rotating
# (Indeterminate) value look settled.
_EXPS = ("23/10", "51/10", "73/10", "91/10", "142/10", "217/10", "283/10", "414/10", "583/10", "817/10", "1383/10")


def _samples(point: str, side: int):
    """Sample abscissae approaching the point from one side (+1 above / -1 below), as exp(c) (or a +- exp(-c)): a
    transcendental abscissa keeps the substitution symbolic, so (1 + 2/s^2)^(1/s^2) is not expanded as an exact
    rational power with 10^120 in the exponent (GBs of memory), and x^(1/x)-type powers are not integer powers."""
    if point == "oo":
        return [f"exp({c})" for c in _EXPS]
    if point == "-oo":
        return [f"-exp({c})" for c in _EXPS]
    sg = "+" if side > 0 else "-"
    return [f"({point}) {sg} exp(-({c}))" for c in _EXPS[1:]]


def _ball(ws, api, f, xs, x):
    import mpmath
    try:
        with api.time_limit(2.0):
            b = api.evaluate(f, {x: ws.parse(xs)}, backend="arb", digits=30)
    except Exception:  # noqa: BLE001
        return None
    try:
        re, im = mpmath.mpf(b.real), mpmath.mpf(b.imag)
    except Exception:  # noqa: BLE001
        return None
    if not (mpmath.isfinite(re) and mpmath.isfinite(im)):
        return None
    v = mpmath.mpc(re, im)
    rad = b.radius
    mag = abs(v)
    if rad == float("inf") or rad != rad:
        if mag > mpmath.mpf(10) ** 300:
            return v      # huge value: Arb returned it at the requested relative accuracy
        return None
    if rad > 1e-12 * max(1.0, float(min(mag, mpmath.mpf(10) ** 300))):
        return None
    return v


def _direction_verdict(t, d):
    """Samples t (|f| growing) against the claimed unit direction d: 'ok' when |f| is large and f/|f| is near d or
    approaching it, 'suspect' when |f| shrinks or the direction has settled elsewhere."""
    dirs = [v / abs(v) for v in t if v != 0]
    if len(dirs) < 3:
        return "inconclusive"
    err = [abs(u - d) for u in dirs]
    big = all(abs(v) > 10 ** 6 for v in t[-2:])
    if abs(t[2]) < abs(t[1]) < abs(t[0]) < 1:
        return "suspect"
    if err[-1] < 1e-3 and (big or abs(t[2]) > abs(t[1]) > abs(t[0])):
        return "ok"
    if max(abs(dirs[0] - dirs[1]), abs(dirs[1] - dirs[2])) < 1e-9 and err[-1] > 1e-6:
        return "suspect"
    if err[-1] < err[-2] < err[-3] and abs(t[2]) > abs(t[1]) > abs(t[0]):
        return "ok"
    if err[-1] > 0.5 and err[-2] > 0.5 and err[-3] > 0.5 and big:
        return "suspect" if max(abs(dirs[0] - dirs[1]), abs(dirs[1] - dirs[2])) < 1e-3 else "inconclusive"
    return "inconclusive"


def classify(ws, api, f, x, point, side, claim):
    """'ok' | 'suspect' | 'inconclusive' for a decided claim (Expr, oo, -oo, zoo, Indeterminate, Directed)."""
    import mpmath
    sides = [side] if side else [1, -1]
    if point in ("oo", "-oo"):
        sides = [1]
    seqs = []
    for s in sides:
        vs = [_ball(ws, api, f, xs, x) for xs in _samples(point, s)]
        seqs.append([v for v in vs if v is not None])
    claim_s = repr(claim)
    with mpmath.workdps(40):
        if claim is api.Indeterminate:
            # one side oscillating, or two sides converging to different values: suspect only if every side
            # settles and (two-sided) they agree
            lims = []
            for vs in seqs:
                if len(vs) < 3:
                    return "inconclusive"
                t = vs[-3:]
                # settled: equal to 1e-9 relative to the samples' size (a rotating value of modulus 1e-13 is not
                # settled), or shrinking to 0
                sc = max(abs(v) for v in t)
                if max(abs(t[0] - t[1]), abs(t[1] - t[2])) <= 1e-9 * sc or abs(t[2]) < 1e-3 * abs(t[1]) < \
                        1e-6 * abs(t[0]) or sc < 1e-40:
                    lims.append(t[-1])
                else:
                    return "ok"
            if len(lims) == 2 and abs(lims[0] - lims[1]) < 1e-6 * max(1, abs(lims[0])):
                return "suspect"
            return "suspect" if len(lims) == 1 else "ok"
        verdicts = []
        for vs in seqs:
            if len(vs) < 3:
                verdicts.append("inconclusive")
                continue
            t = vs[-3:]
            settled = max(abs(t[0] - t[1]), abs(t[1] - t[2])) < 1e-9 * max(1, abs(t[-1]))
            if claim is api.oo or claim is api._minus_oo:
                sg = 1 if claim is api.oo else -1
                reals = all(abs(v.imag) <= 1e-9 * max(1, abs(v)) for v in t)
                if reals and all(sg * v.real > 10 ** 6 for v in t[-2:]):
                    verdicts.append("ok")
                elif settled:
                    verdicts.append("suspect")
                elif not reals:
                    verdicts.append(_direction_verdict(t, mpmath.mpc(sg)))
                elif reals and all(sg * v.real < -10 for v in t) and not sg * t[2].real > sg * t[1].real > \
                        sg * t[0].real:
                    # wrong sign and not moving toward the claim (e^3 - log(log(sqrt x)) -> -oo is still +15.8 at
                    # x = e^138 but decreasing)
                    verdicts.append("suspect")
                elif reals and sg * t[2].real > sg * t[1].real > sg * t[0].real and sg * t[2].real > 1:
                    verdicts.append("ok")
                else:
                    verdicts.append("inconclusive")
                continue
            if isinstance(claim, api.DirectedInfinity):
                d = _ball(ws, api, claim.direction, "0", x)
                if d is None or abs(abs(d) - 1) > 1e-9:
                    verdicts.append("inconclusive" if d is not None else "suspect")
                elif settled:
                    verdicts.append("suspect")
                else:
                    verdicts.append(_direction_verdict(t, d))
                continue
            if claim is api.zoo:
                if all(abs(v) > 10 ** 6 for v in t[-2:]):
                    verdicts.append("ok")
                elif settled:
                    verdicts.append("suspect")
                elif abs(t[2]) > abs(t[1]) > abs(t[0]) > 1:
                    verdicts.append("ok")
                else:
                    verdicts.append("inconclusive")
                continue
            L = _ball(ws, api, claim, "0", x)
            if L is None:
                return "inconclusive"
            sc = max(1, abs(L))
            errs = [abs(v - L) for v in vs]
            if min(errs[-2:]) < 1e-6 * sc:
                verdicts.append("ok")
            elif settled:
                verdicts.append("suspect")
            elif errs[-1] < errs[-2] < errs[-3] and errs[-1] < 5e-2 * sc:
                verdicts.append("ok")
            elif errs[-1] > errs[-2] > errs[-3] and errs[-1] > 1e3 * sc:
                verdicts.append("suspect")
            else:
                verdicts.append("inconclusive")
    if "suspect" in verdicts:
        return "suspect"
    if all(v == "ok" for v in verdicts):
        return "ok"
    return "inconclusive"


# ------------------------------------------------------------------------------------------------ worker

_WS = None


def _init():
    global _WS
    import wolfsymb as ws
    from wolfsymb import api
    _WS = (ws, api)


class _Timeout(Exception):
    pass


def _alarm(signum, frame):
    raise _Timeout()


def run_case(case, timeout=2.0, phase=None):
    ws, api = _WS
    x = ws.parse("x")
    out = dict(case)
    try:
        f = ws.parse(case["f"])
    except Exception as ex:  # noqa: BLE001
        out.update(status="parse-error", error=str(ex)[:200])
        return out
    pt = {"oo": ws.oo, "-oo": api._minus_oo}[case["point"]] if case["point"] in ("oo", "-oo") else \
        ws.parse(case["point"])
    if phase:
        phase("limit")
    signal.signal(signal.SIGALRM, _alarm)
    signal.setitimer(signal.ITIMER_REAL, timeout + 1)
    t0 = time.perf_counter()
    try:
        with api.time_limit(timeout):
            r = ws.limit(f, x, pt, case["side"])
    except _Timeout:
        out.update(status="timeout")
        return out
    except MemoryError:
        out.update(status="resource", error="MemoryError in limit")
        return out
    except Exception as ex:  # noqa: BLE001
        signal.setitimer(signal.ITIMER_REAL, 0)
        budget = "Budget" in type(ex).__name__ or "budget" in str(ex).lower() or "deadline" in str(ex).lower()
        out.update(status="timeout" if budget else "error", error=f"{type(ex).__name__}: {str(ex)[:200]}")
        return out
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
    out["time"] = time.perf_counter() - t0
    out["result"] = repr(r) if not isinstance(r, ws.Expr) else str(r)
    if r is ws.Unknown:
        out["status"] = "unknown"
        return out
    side = {"both": 0, "+": 1, "-": -1}[case["side"]]
    if phase:
        phase("check")
    signal.setitimer(signal.ITIMER_REAL, 30)
    try:
        out["status"] = classify(ws, api, f, x, case["point"], side, r)
    except _Timeout:
        out["status"] = "inconclusive"
    except Exception as ex:  # noqa: BLE001
        out.update(status="inconclusive", error=f"check: {type(ex).__name__}: {str(ex)[:200]}")
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
    try:
        out["mma"] = ws.to_mathematica(f)
    except Exception:  # noqa: BLE001
        pass
    return out


RSS_CAP = 1_500_000_000     # bytes per worker; macOS does not enforce RLIMIT_AS/RLIMIT_DATA, so the parent polls RSS


def _worker(conn, timeout):
    import resource
    try:
        resource.setrlimit(resource.RLIMIT_AS, (RSS_CAP, RSS_CAP))     # effective on Linux; refused on macOS
    except (ValueError, OSError):
        pass
    _init()
    while True:
        case = conn.recv()
        if case is None:
            return
        r = run_case(case, timeout, phase=lambda p: conn.send(("phase", p)))
        r["maxrss_mb"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1 << 20 if sys.platform == "darwin"
                                                                                   else 1 << 10))
        conn.send(r)


def _rss(pids):
    """Physical footprint in bytes of each pid (proc_pid_rusage ri_phys_footprint: includes compressed memory, as
    psutil's uss does; `ps -o rss` hides it). Falls back to ps where libproc is missing."""
    import ctypes
    import subprocess
    if not pids:
        return {}
    try:
        lib = ctypes.CDLL("/usr/lib/libproc.dylib")

        class RU(ctypes.Structure):
            _fields_ = [("ri_uuid", ctypes.c_uint8 * 16)] + [(n, ctypes.c_uint64) for n in (
                "ri_user_time ri_system_time ri_pkg_idle_wkups ri_interrupt_wkups ri_pageins ri_wired_size "
                "ri_resident_size ri_phys_footprint ri_proc_start_abstime ri_proc_exit_abstime ri_child_user_time "
                "ri_child_system_time ri_child_pkg_idle_wkups ri_child_interrupt_wkups ri_child_pageins "
                "ri_child_elapsed_abstime ri_diskio_bytesread ri_diskio_byteswritten").split()]
        out = {}
        for p in pids:
            r = RU()
            if lib.proc_pid_rusage(p, 2, ctypes.byref(r)) == 0:
                out[p] = max(r.ri_phys_footprint, r.ri_resident_size)
        return out
    except Exception:  # noqa: BLE001
        pass
    try:
        txt = subprocess.run(["ps", "-o", "pid=,rss=", "-p", ",".join(str(p) for p in pids)], capture_output=True,
                             text=True, timeout=5).stdout
    except Exception:  # noqa: BLE001
        return {}
    out = {}
    for line in txt.split("\n"):
        parts = line.split()
        if len(parts) == 2:
            out[int(parts[0])] = int(parts[1]) * 1024
    return out


def run_all(cases, workers, timeout, hard=15.0, on_result=None, rss_cap=RSS_CAP):
    """Run the cases in `workers` subprocesses. A worker whose resident memory exceeds `rss_cap` (polled every 0.1 s)
    or that holds a case longer than `hard` seconds (a kernel call ignoring the time budget) is killed and replaced;
    the case is recorded as `resource` / `timeout` with the phase (limit or numeric check) it was in."""
    # fork after the kernel is loaded can deadlock (FLINT threads): spawn then
    ctx = mp.get_context("spawn" if "wolfsymb._core" in sys.modules else "fork")
    todo = list(reversed(cases))
    slots = []          # [process, connection, case, started, phase]
    peak = [0]

    def spawn():
        a, b = ctx.Pipe()
        pr = ctx.Process(target=_worker, args=(b, timeout), daemon=True)
        pr.start()
        return [pr, a, None, 0.0, None]

    out = []

    def done(r):
        out.append(r)
        if on_result:
            on_result(r, len(out))

    for _ in range(min(workers, len(cases))):
        slots.append(spawn())
    last_poll = 0.0
    while todo or any(sl[2] is not None for sl in slots):
        rss = {}
        if time.time() - last_poll > 0.1:
            rss = _rss([sl[0].pid for sl in slots])
            last_poll = time.time()
            if rss:
                peak[0] = max(peak[0], max(rss.values()))
        for i, sl in enumerate(slots):
            pr, conn, case, started, ph = sl
            if case is None and todo:
                sl[2] = todo.pop()
                sl[3] = time.time()
                sl[4] = None
                conn.send(sl[2])
                continue
            if case is None:
                continue
            over = rss.get(pr.pid, 0) > rss_cap
            if not over and conn.poll():
                try:
                    msg = conn.recv()
                except EOFError:
                    pr.join(1)
                    done(dict(case, status="error", error=f"worker died in {ph}"))
                    slots[i] = spawn()
                    continue
                if isinstance(msg, tuple) and msg and msg[0] == "phase":
                    sl[4] = msg[1]
                    continue
                sl[2] = None
                done(msg)
            elif over or time.time() - started > hard or not pr.is_alive():
                pr.kill()
                pr.join(1)
                if over:
                    r = dict(case, status="resource", error=f"RSS {rss[pr.pid] / 1e9:.2f} GB in {ph}")
                else:
                    r = dict(case, status="timeout", error=f"hard timeout in {ph}" if pr.exitcode in (None, -9)
                             else f"worker died in {ph}")
                done(r)
                slots[i] = spawn()
        time.sleep(0.002)
    for sl in slots:
        try:
            sl[1].send(None)
        except (BrokenPipeError, OSError):
            pass
        sl[0].join(1)
        if sl[0].is_alive():
            sl[0].kill()
    run_all.peak_rss = peak[0]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--n", type=int, default=4000)
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--timeout", type=float, default=2.0)
    ap.add_argument("--out", default=None)
    ap.add_argument("--only", default=None, help="comma-separated case ids")
    args = ap.parse_args()
    cases = make_cases(args.seed, args.n)
    if args.only:
        keep = set(args.only.split(","))
        cases = [c for c in cases if c["id"] in keep]
    t0 = time.time()

    def report(r, k):
        if r["status"] == "suspect":
            print(f"SUSPECT {r['id']}: limit({r['f']}, x -> {r['point']} [{r['side']}]) = {r['result']}", flush=True)
        if k % 500 == 0:
            print(f"... {k}/{len(cases)} ({time.time() - t0:.0f} s)", file=sys.stderr, flush=True)

    res = run_all(cases, args.workers, args.timeout, on_result=report)
    res.sort(key=lambda r: int(r["id"].split("-")[1]))
    cnt = collections.Counter(r["status"] for r in res)
    decided = sum(cnt[k] for k in ("ok", "suspect", "inconclusive"))
    print(f"seed {args.seed}: {len(res)} cases, decided {decided} (ok {cnt['ok']}, inconclusive "
          f"{cnt['inconclusive']}, suspect {cnt['suspect']}), unknown {cnt['unknown']}, timeout {cnt['timeout']}, "
          f"error {cnt['error']}, resource {cnt['resource']}, parse-error {cnt['parse-error']}; peak worker RSS "
          f"{run_all.peak_rss / 1e9:.2f} GB; {time.time() - t0:.0f} s")
    for r in res:
        if r["status"] in ("resource", "timeout"):
            print(f"{r['status'].upper()} {r['id']}: limit({r['f']}, x -> {r['point']} [{r['side']}]) {r.get('error', '')}")
    path = args.out or os.path.join(HERE, f"results-{args.seed}.json")
    with open(path, "w") as fh:
        json.dump(res, fh, indent=0)


if __name__ == "__main__":
    main()
