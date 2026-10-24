"""Polynomial expansion against FORM (V1 §7: "within 1.5x of FORM").

    WOLFSYMB_FORM=/path/to/form python -m tests.benchmarks.form_bench

Each task runs in FORM (one process per run, wall time) and in WolfSymb (one thread and the
default threads, best of five); the numbers of terms must agree.
"""

import os
import re
import shutil
import subprocess
import sys
import tempfile
import time

import wolfsymb as ws

TASKS = {
    # name: (FORM symbols, FORM body that defines G, WolfSymb builder)
    "fateman_20": ("x,y,z,t", "Local F = (1+x+y+z+t)^20;\n.sort\nLocal G = F*(F+1);\n.sort\nDrop F;",
                   lambda x, y, z, t, u: (lambda f: ws.expand(f * (f + 1)))(ws.expand((1 + x + y + z + t) ** 20))),
    "power_3_60": ("x,y,z", "Local G = (x+y+z)^60;",
                   lambda x, y, z, t, u: ws.expand((x + y + z) ** 60)),
    "product_6_12": ("x,y,z,t,u", "Local A = (1+x+y+z+t+u)^12;\nLocal B = (1-x+2*y-z+t-3*u)^12;\n.sort\n"
                     "Local G = A*B;\n.sort\nDrop A,B;",
                     lambda x, y, z, t, u: ws.expand(ws.expand((1 + x + y + z + t + u) ** 12)
                                                     * ws.expand((1 - x + 2 * y - z + t - 3 * u) ** 12))),
    "power_8_10": ("x1,x2,x3,x4,x5,x6,x7,x8", "Local G = (1+x1+x2+x3+x4+x5+x6+x7+x8)^10;",
                   lambda *v: ws.expand((1 + ws.add(*ws.symbols(" ".join(f"{v[0]}w{i}" for i in range(1, 9))))) ** 10)),
    "rational_4_30": ("x,y,z", "Local G = (1+x/2+y/3+z/5)^30;",
                      lambda x, y, z, t, u: ws.expand((1 + x / 2 + y / 3 + z / 5) ** 30)),
    "cancel_2_200": ("x,y", "Local G = (x+y)^200-(x-y)^200;",
                     lambda x, y, z, t, u: ws.expand((x + y) ** 200 - (x - y) ** 200)),
    "dense_2_150": ("x,y", "Local A = (1+x+y)^150;\nLocal B = (1-x+y)^150;\n.sort\nLocal G = A*B;\n.sort\nDrop A,B;",
                    lambda x, y, z, t, u: ws.expand(ws.expand((1 + x + y) ** 150) * ws.expand((1 - x + y) ** 150))),
}


def form_binary():
    return os.environ.get("WOLFSYMB_FORM") or shutil.which("form")


def run_form(binary, symbols, body):
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "task.frm")
        with open(path, "w") as f:
            f.write(f"Symbols {symbols};\n{body}\n.end\n")
        best, terms = float("inf"), None
        for _ in range(3):
            t = time.perf_counter()
            out = subprocess.run([binary, path], capture_output=True, text=True, cwd=d)
            best = min(best, time.perf_counter() - t)
            found = re.findall(r"^\s*G\s+Terms in output\s*=\s*(\d+)", out.stdout, re.M)
            terms = int(found[-1]) if found else None
        return best, terms


def run_wolfsymb(builder, threads):
    before = ws.get_threads()
    ws.set_threads(threads)
    try:
        best, terms = float("inf"), None
        for k in range(5):
            syms = ws.symbols(" ".join(f"{v}{threads}r{k}" for v in "xyztu"))  # fresh nodes: no cached results
            t = time.perf_counter()
            g = builder(*syms)
            best = min(best, time.perf_counter() - t)
            terms = ws.term_count(g)
        return best, terms
    finally:
        ws.set_threads(before)


def main():
    binary = form_binary()
    if not binary:
        sys.exit("FORM not found: set WOLFSYMB_FORM or put form on PATH")
    print("| Task | WolfSymb, 1 thread | WolfSymb, 8 threads | FORM | Speedup (1 thread) | Terms |")
    print("|---|---:|---:|---:|---:|---:|")
    for name, (symbols, body, builder) in TASKS.items():
        tf, nf = run_form(binary, symbols, body)
        t1, n1 = run_wolfsymb(builder, 1)
        t8, n8 = run_wolfsymb(builder, 8)
        assert n1 == n8 == nf, (name, n1, n8, nf)
        print(f"| {name} | {1e3 * t1:.1f} ms | {1e3 * t8:.1f} ms | {1e3 * tf:.0f} ms | {tf / t1:.0f}x | {n1} |", flush=True)


if __name__ == "__main__":
    main()
