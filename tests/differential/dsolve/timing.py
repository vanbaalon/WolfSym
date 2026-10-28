"""Cold timings of the dsolve corpus against Mathematica (wave 9, W9-3).

    .venv/bin/python tests/differential/dsolve/timing.py run [name,...]   # -> timing_wolfsymb.json
    (Mathematica: timing.wl through Wolfbook on the existing kernel -> timing_mathematica.json)
    .venv/bin/python tests/differential/dsolve/timing.py compare           # table, median ratio, rows below 1x

WolfSymb: the median of 3 cold runs per equation (every result cache cleared before each run: the simplify memo and
the kernel's polynomial memo, the Risch cache, the algebraic-number and zero-test caches); imports and one unrelated
warm-up solve happen before the first case. Mathematica: the median of 5 runs, ClearSystemCache[] before each.
"""
from __future__ import annotations

import json
import statistics
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))


def clear_caches():
    from wolfsymb import algebraic, risch, simplifyext, zerotest
    simplifyext.memo_clear()
    risch._CACHE.clear()
    algebraic._ALGNUM_CACHE.clear()
    algebraic._ENCLOSURE_CACHE.clear()
    zerotest._NZ_CACHE.clear()
    zerotest._PT_CACHE.clear()


def run(only=None, reps=3):
    from corpus import CASES
    from wolfsymb import diff, dsolve, function, symbol
    x = symbol("x")
    y = function("y", 1)
    Y = y(x)
    D = lambda k=1: diff(Y, x, k)                       # noqa: E731
    dsolve(diff(Y, x) - Y, Y)                           # warm-up (imports, rule tables)
    rows = []
    for name, cls, build, expect in CASES:
        if only and name not in only:
            continue
        eq = build(Y, D, x)
        ts = []
        err = None
        for _ in range(reps):
            clear_caches()
            t = time.perf_counter()
            try:
                dsolve(eq, Y)
            except Exception as ex:  # noqa: BLE001 - recorded
                err = f"{type(ex).__name__}: {str(ex)[:120]}"
            ts.append(time.perf_counter() - t)
        rows.append(dict(name=name, cls=cls, seconds=statistics.median(ts), samples=ts, error=err))
        print(f"{name:22s} {cls:11s} {rows[-1]['seconds'] * 1e3:8.2f} ms {err or ''}", flush=True)
    out = HERE / "timing_wolfsymb.json"
    if only and out.exists():
        old = {r["name"]: r for r in json.loads(out.read_text())}
        old.update({r["name"]: r for r in rows})
        rows = list(old.values())
    out.write_text(json.dumps(rows, indent=1) + "\n")


def compare():
    ws = {r["name"]: r for r in json.loads((HERE / "timing_wolfsymb.json").read_text())}
    mm = {r["name"]: r for r in json.loads((HERE / "timing_mathematica.json").read_text())}
    ratios, slow = [], []
    for name, a in ws.items():
        b = mm.get(name)
        if not b or b.get("seconds") is None or a.get("error"):
            print(f"{name:22s} {'-':>9s}")
            continue
        r = b["seconds"] / a["seconds"]
        ratios.append(r)
        if r < 1:
            slow.append(name)
        print(f"{name:22s} {a['seconds'] * 1e3:9.2f} ms {b['seconds'] * 1e3:9.2f} ms {r:7.2f}x")
    print(f"median {statistics.median(ratios):.2f}x over {len(ratios)}; below 1x: {len(slow)} {slow}")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "run"
    if cmd == "run":
        run(set(sys.argv[2].split(",")) if len(sys.argv) > 2 else None)
    else:
        compare()
