"""Kernel benchmarks (V1 §7). Run: python tests/benchmarks/bench_kernel.py

Each task prints the median of several runs. The matching Mathematica code is
in MATHEMATICA so both sides time the same computation.
"""

import statistics
import sys
import time

import wolfsymb as ws

MATHEMATICA = {
    "fateman_20": "f = (1 + x + y + z + t)^20; {Length[Expand[f (f + 1)]]}",
    "together_40": "Together[Sum[1/(x + k y + k^2), {k, 1, 40}]];",
    "cancel_gcd": "Cancel[Expand[(x + y + 1)^12 (x - y)^5]/Expand[(x + y + 1)^7 (x + 2 y)^3]];",
    "diff_dag": "e = x; Do[e = Sin[e] + e^2, {12}]; D[e, {x, 3}];",
    "expand_gaussian": "Expand[(x + I y + 1/2)^60];",
}


def fateman_20():
    x, y, z, t = ws.symbols("x y z t")
    f = (1 + x + y + z + t) ** 20
    p = ws.expand(f * (f + 1))
    assert ws.term_count(p) == 135751
    return p


def together_40():
    x, y = ws.symbols("x y")
    s = sum(1 / (x + k * y + k * k) for k in range(1, 41))
    return ws.together(s)


def cancel_gcd():
    x, y = ws.symbols("x y")
    a = ws.expand((x + y + 1) ** 12 * (x - y) ** 5)
    b = ws.expand((x + y + 1) ** 7 * (x + 2 * y) ** 3)
    return ws.cancel(a / b)


def diff_dag():
    x = ws.symbol("x")
    e = x
    for _ in range(12):
        e = ws.sin(e) + e**2
    return ws.diff(e, x, 3)


def expand_gaussian():
    x, y = ws.symbols("x y")
    return ws.expand((x + ws.I * y + ws.rational(1, 2)) ** 60)


TASKS = [fateman_20, together_40, cancel_gcd, diff_dag, expand_gaussian]


def run(repeats=3):
    rows = []
    for task in TASKS:
        times = []
        for _ in range(repeats):
            t0 = time.perf_counter()
            task()
            times.append(time.perf_counter() - t0)
        rows.append((task.__name__, statistics.median(times)))
    return rows


if __name__ == "__main__":
    repeats = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    for name, seconds in run(repeats):
        print(f"{name:18s} {seconds * 1000:10.1f} ms")
