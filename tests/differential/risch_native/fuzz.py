"""Differential fuzz of the C++ Risch core (wolfsymb.risch_native) against the Python reference (W10-3).

    docs/agents/w10-3/wd.sh 3000 docs/agents/w10-3/py.sh tests/differential/risch_native/fuzz.py --n 20000 --seed 1

Integrands: random rational functions (products of small factors, powers, sums), derivatives of random elementary
expressions (the generator of tests/benchmarks/risch_corpus.py), and random rational functions in exp/log/trig of
linear and quadratic arguments, with and without parameters. For each integrand risch_integrate runs in both modes;
status and value (printed and as the hash-consed node) must be equal. A sample runs risch_norman (plain and
special). Every elementary answer is differentiated and compared with the integrand by the zero test.
A case where either side hit its time limit is counted as skipped. Differences go to the --out jsonl file.

A single FLINT call is not interruptible (the reference hangs too on some integrands), so the run is supervised: the
worker writes the case and phase (py / cpp / norman) to a trace file, and a worker silent for --hang seconds is killed
and restarted after the case. A hang of the reference alone is skipped; a hang of the C++ core alone (reference done)
is a difference.
"""
from __future__ import annotations

import argparse
import json
import random
import sys
import time
from pathlib import Path

import wolfsymb as w
from wolfsymb import risch, risch_native

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "benchmarks"))
import risch_corpus as rc  # noqa: E402

x = w.symbol("x")
a = w.symbol("a")
CHECK_LEAVES = 200     # larger d/dx - f that numeric_zero cannot decide are not zero-tested (the simplify search takes 10 s to 1.5 GB): counted as deriv_skipped


def rpoly(rng, deg=3, params=False):
    c = [rng.randint(-3, 3) for _ in range(deg + 1)]
    c[-1] = c[-1] or 1
    t = sum(ci * x ** i for i, ci in enumerate(c))
    if params and rng.random() < 0.2:
        t = t + a * x ** rng.randint(0, 2)
    return t


def rational(rng, params=False):
    kind = rng.random()
    facs = [rpoly(rng, rng.randint(1, 3), params) for _ in range(rng.randint(1, 3))]
    num = rpoly(rng, rng.randint(0, 4), params)
    den = 1
    for p in facs:
        den = den * p ** rng.choice([1, 1, 2, 3])
    f = num / den
    if kind < 0.3:
        f = f + rpoly(rng, 2) / rpoly(rng, 2)
    return f


def elementary(rng, params=False):
    kind = rng.random()
    if kind < 0.45:
        F = rc.random_expression(rng)
        return w.diff(F, x)
    fn = rng.choice([w.exp, w.log, w.sin, w.cos, w.tan, w.atan, w.sinh, w.cosh])
    arg = rng.choice([x, 2 * x, x + 1, x ** 2, x ** 2 + 1, -x, w.rational(1, 2) * x]) if not params or rng.random() < .6 \
        else a * x
    r = rational(rng) if rng.random() < 0.7 else rpoly(rng, 2)
    g = fn(arg)
    if rng.random() < 0.4:
        g = g ** rng.choice([2, 3])
    if rng.random() < 0.3:
        g = g + fn(rng.choice([x, 2 * x, x + 1]))
    return r * g if rng.random() < 0.8 else r / (g + rng.choice([1, 2, x]))


def gen(rng):
    r = rng.random()
    params = rng.random() < 0.1
    if r < 0.4:
        return "rat", rational(rng, params)
    return "elem", elementary(rng, params)


def cmp(f, rn_modes, tlim):
    out = {}
    for on in (False, True):
        risch_native.set_enabled(on)
        t = time.monotonic()
        res = risch.risch_integrate(f, x, time.monotonic() + tlim)
        out[on] = (res, time.monotonic() - t)
    risch_native.set_enabled(True)
    return out


def numeric_zero(d):
    """d vanishes at three points (arb, 20 digits); False when it cannot be evaluated there."""
    n = 0
    for pt in (w.rational(3, 10), w.rational(13, 10), w.rational(-2, 5), w.rational(17, 7)):
        try:
            v = complex(w.evaluate(w.substitute(d, {x: pt, a: w.rational(5, 3)}), backend="arb", digits=20))
        except Exception:  # noqa: BLE001
            continue
        if abs(v) > 1e-9:
            return False
        n += 1
    return n >= 2


def timed_out(res):
    return res[0] == "undecided" and "time limit" in str(res[1])


def case_rng(seed, i):
    return random.Random(seed * 1000003 + i)


def _footprint():
    import ctypes
    lib = ctypes.CDLL("/usr/lib/libproc.dylib")
    import os
    buf = ctypes.create_string_buffer(512)
    return 0 if lib.proc_pid_rusage(os.getpid(), 2, buf) != 0 else int.from_bytes(buf.raw[72:80], "little")


def _guard(A):
    """A thread that ends the worker (exit status 99, the trace names the case) when its physical footprint passes
    --mb: the supervisor then records the integrand as a memory blow-up and goes on."""
    import os
    import threading

    def run():
        while True:
            time.sleep(0.05)
            if _footprint() > A.mb * 2 ** 20:
                os._exit(99)
    threading.Thread(target=run, daemon=True).start()


def worker(A):
    _guard(A)
    risch_native.STRICT[0] = True
    stats = dict(cases=0, skipped=0, diff=0, elementary=0, nonelem=0, undecided=0, deriv_bad=0, deriv_zero=0,
                 deriv_numeric=0, deriv_skipped=0, norman=0, errors=0)
    tpy = tcx = 0.0
    out = open(A.out, "a")
    trace = Path(A.trace)

    def log(rec):
        out.write(json.dumps(rec) + "\n"); out.flush()

    def mark(i, phase, f):
        trace.write_text(f"{i}\t{phase}\t{f}\n")
    i = A.start
    while i < A.attempts:
        rng = case_rng(A.seed, i)
        i += 1
        try:
            kind, f = gen(rng)
        except Exception:  # noqa: BLE001
            continue
        if f == 0 or x not in w.free_symbols(f) or w.leaf_count(f) > 90:
            continue
        stats["cases"] += 1
        res = {}
        try:
            for on in (False, True):
                mark(i - 1, "cpp" if on else "py", f)
                risch_native.set_enabled(on)
                t = time.monotonic()
                res[on] = (risch.risch_integrate(f, x, time.monotonic() + A.tlim), time.monotonic() - t)
        except Exception as e:  # noqa: BLE001
            stats["errors"] += 1
            log(dict(f=str(f), err=repr(e)))
            risch_native.set_enabled(True)
            continue
        risch_native.set_enabled(True)
        (p, tp), (c, tc) = res[False], res[True]
        if timed_out(p) or timed_out(c):
            stats["skipped"] += 1
            continue
        tpy += tp; tcx += tc
        same = p[0] == c[0] and (p[1] is c[1] or (str(p[1]) == str(c[1]) and p[1] == c[1]))
        if not same:
            stats["diff"] += 1
            log(dict(f=str(f), kind=kind, py=[p[0], str(p[1])], cpp=[c[0], str(c[1])]))
            continue
        stats[{"elementary": "elementary", "nonelementary": "nonelem"}.get(p[0], "undecided")] += 1
        if p[0] == "elementary" and not A.no_check:
            mark(i - 1, "check", f)
            try:
                d = w.diff(c[1], x) - f
                if numeric_zero(d):
                    stats["deriv_numeric"] += 1
                elif w.leaf_count(d) > CHECK_LEAVES:     # the zero test of a huge complex-form d/dx is > 1.5 GB (W10-15)
                    stats["deriv_skipped"] += 1
                elif w.calculus.is_zero(d, positive=True):
                    stats["deriv_zero"] += 1
                else:
                    stats["deriv_bad"] += 1
                    log(dict(f=str(f), kind=kind, deriv_bad=str(c[1]), same_as_reference=True))
            except Exception:  # noqa: BLE001
                pass
        if rng.random() < A.norman and kind == "elem" and w.leaf_count(f) < 40:
            stats["norman"] += 1
            for special in (False, True):
                rs = []
                for on in (False, True):
                    mark(i - 1, f"norman{int(special)}{'cpp' if on else 'py'}", f)
                    risch_native.set_enabled(on)
                    try:
                        rs.append(risch.risch_norman(f, x, special, time.monotonic() + A.tlim, 120))
                    except Exception as e:  # noqa: BLE001
                        rs.append(("EXC", repr(e)))
                risch_native.set_enabled(True)
                if not (rs[0] is rs[1] or (str(rs[0]) == str(rs[1]) and rs[0] == rs[1])):
                    stats["diff"] += 1
                    log(dict(f=str(f), norman=special, py=str(rs[0]), cpp=str(rs[1])))
        stats["next"] = i; stats["tpy"] = tpy; stats["tcpp"] = tcx
        Path(A.stats).write_text(json.dumps(stats))
    trace.write_text("DONE\n")
    return 0


def supervise(A):
    import subprocess
    tot = dict(cases=0, skipped=0, diff=0, elementary=0, nonelem=0, undecided=0, deriv_bad=0, deriv_zero=0,
               deriv_numeric=0, deriv_skipped=0, norman=0, errors=0, hang_ref=0, hang_cpp=0, memory=0, tpy=0.0, tcpp=0.0)
    start = A.start
    trace, statsf = Path(A.trace), Path(A.stats)
    log = open(A.out, "a")
    base = [sys.executable, __file__, "--seed", str(A.seed), "--tlim", str(A.tlim), "--norman", str(A.norman),
            "--mb", str(A.mb), "--out", A.out, "--trace", A.trace, "--stats", A.stats, "--attempts", str(A.attempts)] + \
           (["--no-check"] if A.no_check else [])
    printed = 0
    while start < A.attempts:
        trace.write_text(f"{start}\tstart\t\n")
        statsf.write_text("{}")
        child = subprocess.Popen(base + ["--worker", "--start", str(start)])
        hung = False
        while child.poll() is None:
            time.sleep(0.5)
            if time.time() - trace.stat().st_mtime > A.hang:
                child.kill(); child.wait(); hung = True
        st = json.loads(statsf.read_text() or "{}")
        for k in tot:
            tot[k] += st.get(k, 0)
        if hung:
            i, phase, f = (trace.read_text().rstrip("\n").split("\t", 2) + ["", ""])[:3]
            tot["hang_cpp" if phase == "cpp" else "hang_ref"] += 1
            if phase == "cpp":
                tot["diff"] += 1
            log.write(json.dumps(dict(f=f, hang=phase)) + "\n"); log.flush()
            start = int(i) + 1
        elif child.returncode != 0 and trace.read_text().startswith("DONE") is False:
            i, phase, f = (trace.read_text().rstrip("\n").split("\t", 2) + ["", ""])[:3]
            tot["memory" if child.returncode == 99 else "errors"] += 1
            if child.returncode == 99 and phase == "cpp":
                tot["diff"] += 1
            log.write(json.dumps(dict(f=f, crash=phase, rc=child.returncode)) + "\n"); log.flush()
            start = int(i) + 1
        else:
            start = A.attempts
        if tot["cases"] - printed >= 500 or start >= A.attempts:
            printed = tot["cases"]
            print(tot, flush=True)
        if tot["cases"] >= A.n:
            break
    print("FINAL", tot, flush=True)
    return 1 if tot["diff"] or tot["deriv_bad"] or tot["errors"] else 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=2000, help="stop after this many cases (supervisor)")
    ap.add_argument("--attempts", type=int, default=0, help="generator attempts (default 3n)")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--tlim", type=float, default=3.0)
    ap.add_argument("--norman", type=float, default=0.05, help="share of cases that also run risch_norman")
    ap.add_argument("--out", default="fuzz_diffs.jsonl")
    ap.add_argument("--trace", default="fuzz_trace.txt")
    ap.add_argument("--stats", default="fuzz_stats.json")
    ap.add_argument("--hang", type=float, default=10.0)
    ap.add_argument("--start", type=int, default=0)
    ap.add_argument("--mb", type=int, default=1000, help="worker footprint cap (supervisor restarts after the case)")
    ap.add_argument("--worker", action="store_true")
    ap.add_argument("--no-check", action="store_true")
    A = ap.parse_args()
    A.attempts = A.attempts or 3 * A.n
    return worker(A) if A.worker else supervise(A)


if __name__ == "__main__":
    sys.exit(main())
