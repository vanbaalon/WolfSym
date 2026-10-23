"""Polylogarithm benchmarks. Run: python tests/benchmarks/bench_polylog.py

MZVs and Euler sums (Hölder convolution in fixed point), HPLs and G (Taylor
path continuation). Timings are best of three, with the MZV cache cleared
before every run. If PARI/GP (`gp`) is on the PATH, the same MZVs and HPLs are
timed with zetamult and polylogmult for comparison.
"""

import itertools
import shutil
import subprocess
import sys
import time

from wolfsymb import polylog as P


def compositions(w):
    for cuts in itertools.product([0, 1], repeat=w - 1):
        out, cur = [], 1
        for c in cuts:
            if c:
                out.append(cur)
                cur = 1
            else:
                cur += 1
        out.append(cur)
        yield tuple(out)


W12 = [w for w in compositions(12) if w[0] >= 2]
W8_SIGNED = [tuple(s * g for s, g in zip(w, signs)) for w in compositions(8)
             for signs in itertools.product([1, -1], repeat=len(w)) if not (w[0] == 1 and signs[0] == 1)]
HPL6 = [list(w) for w in itertools.product([-1, 0, 1], repeat=6)]
GRID = [k / 20 - 0.025 for k in range(1, 21)]
GRID_C = [complex(2 * k / 20 - 1, 0.5) for k in range(1, 21)]

TASKS = {
    "zeta(3,5,3), 100 digits": lambda: P.mzv(3, 5, 3, digits=100),
    "zeta(3,5,3), 1000 digits": lambda: P.mzv(3, 5, 3, digits=1000),
    "zeta(3,5,3), 10000 digits": lambda: P.mzv(3, 5, 3, digits=10000),
    "zeta(2,3,4,5,6), 5000 digits": lambda: P.mzv(2, 3, 4, 5, 6, digits=5000),
    "  race: zeta(2,3,4,5,6), 100 digits, Holder": lambda: P.mzv(2, 3, 4, 5, 6, digits=100, method="holder"),
    "  race: zeta(2,3,4,5,6), 100 digits, Akhilesh": lambda: P.mzv(2, 3, 4, 5, 6, digits=100, method="akhilesh"),
    "  race: zeta(2,3,4,5,6), 1000 digits, Holder": lambda: P.mzv(2, 3, 4, 5, 6, digits=1000, method="holder"),
    "  race: zeta(2,3,4,5,6), 1000 digits, Akhilesh": lambda: P.mzv(2, 3, 4, 5, 6, digits=1000, method="akhilesh"),
    "  race: zeta(2,3,4,5,6), 3000 digits, Holder": lambda: P.mzv(2, 3, 4, 5, 6, digits=3000, method="holder"),
    "  race: zeta(2,3,4,5,6), 3000 digits, Akhilesh": lambda: P.mzv(2, 3, 4, 5, 6, digits=3000, method="akhilesh"),
    "all 1024 weight-12 MZVs, 100 digits (batch)": lambda: P.mzv_batch(W12, digits=100),
    "all 1024 weight-12 MZVs, 100 digits (one by one)": lambda: [P.mzv(*w, digits=100) or P.clear_cache() for w in W12],
    f"all {len(W8_SIGNED)} weight-8 Euler sums, 50 digits (batch)": lambda: P.mzv_batch(W8_SIGNED, digits=50),
    "H(0,1,0,-1,1,0; x), 50 digits, 20 real x in (0,1)": lambda: [P.hpl([0, 1, 0, -1, 1, 0], t, digits=50) for t in GRID],
    "H(0,1,0,-1,1,0; x), 50 digits, 20 complex x": lambda: [P.hpl([0, 1, 0, -1, 1, 0], z, digits=50) for z in GRID_C],
    "all 729 weight-6 HPLs at x = 0.3, 50 digits (batch)": lambda: P.hpl_batch(HPL6, 0.3, digits=50),
    "H(0,1,0,-1,1,0; 3 + i0), 50 digits": lambda: P.hpl([0, 1, 0, -1, 1, 0], 3, digits=50),
    "G(1+2i, -1/2+i, 3, 0; 2-i), 50 digits": lambda: P.G(["1+2*I", "-1/2+I", 3, 0], "2-I", digits=50),
    "G(0,0,1,-1; 1) (Euler sum route), 1000 digits": lambda: P.G([0, 0, 1, -1], 1, digits=1000),
}

GP = {
    "zeta(3,5,3), 100 digits": ("\\p 100", "zetamult([3,5,3])"),
    "zeta(3,5,3), 1000 digits": ("\\p 1000", "zetamult([3,5,3])"),
    "zeta(3,5,3), 10000 digits": ("\\p 10000", "zetamult([3,5,3])"),
    "zeta(2,3,4,5,6), 5000 digits": ("\\p 5000", "zetamult([2,3,4,5,6])"),
    "all 1024 weight-12 MZVs, 100 digits (batch)": ("\\p 100", "zetamultall(12);"),
    "H(0,1,0,-1,1,0; x), 50 digits, 20 real x in (0,1)":
        ("\\p 50", "for(k=1,20,x=k/20-1/40;polylogmult([2,-2,1,2],[1/x,-1,-1,1]))"),
}


def best(f, repeats=3):
    ts = []
    for _ in range(repeats):
        P.clear_cache()
        t = time.perf_counter()
        f()
        ts.append(time.perf_counter() - t)
    return min(ts)


def gp_time(setup, expr):
    script = f"{setup}\nT=getabstime();{expr};print(getabstime()-T);quit\n"
    out = subprocess.run(["gp", "-q", "-f"], input=script, capture_output=True, text=True, timeout=600)
    return float(out.stdout.strip().splitlines()[-1]) / 1000


def main():
    have_gp = shutil.which("gp") is not None
    print(f"{'task':58s} {'WolfSymb':>12s}" + (f" {'PARI/GP':>12s}" if have_gp else ""))
    for name, task in TASKS.items():
        t = best(task)
        row = f"{name:58s} {t * 1e3:10.2f} ms"
        if have_gp and name in GP:
            try:
                row += f" {gp_time(*GP[name]) * 1e3:10.2f} ms"
            except Exception as e:  # pragma: no cover
                row += f" {'(' + type(e).__name__ + ')':>12s}"
        print(row)
        sys.stdout.flush()
    if not have_gp:
        print("(PARI/GP not found: no comparison column)")


if __name__ == "__main__":
    main()
