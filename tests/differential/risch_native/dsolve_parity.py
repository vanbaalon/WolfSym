"""dsolve corpus (tests/differential/dsolve/corpus.py) with the Python Risch reference and the C++ core: the solutions
must be byte-identical; cold timings (median of --reps, caches cleared before each run) per mode.

    docs/agents/w10-3/wd.sh 1500 docs/agents/w10-3/py.sh tests/differential/risch_native/dsolve_parity.py [--out f.json]

Writes nothing under tests/ (the tracked results.json / timing_wolfsymb.json belong to run.py / timing.py).
"""
import argparse
import json
import statistics
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "dsolve"))

from corpus import CASES  # noqa: E402
from wolfsymb import diff, dsolve, function, risch, risch_native, symbol  # noqa: E402

x = symbol("x")
y = function("y", 1)
Y = y(x)
D = lambda k=1: diff(Y, x, k)  # noqa: E731


def clear_caches():
    from wolfsymb import algebraic, simplifyext, zerotest
    simplifyext.memo_clear()
    risch._CACHE.clear()
    algebraic._ALGNUM_CACHE.clear()
    algebraic._ENCLOSURE_CACHE.clear()
    zerotest._NZ_CACHE.clear()
    zerotest._PT_CACHE.clear()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=3)
    ap.add_argument("--out", default="")
    ap.add_argument("--only", default="")
    A = ap.parse_args()
    risch_native.STRICT[0] = True
    dsolve(diff(Y, x) - Y, Y)
    calls = [0]
    cur = risch.risch_integrate

    rows, bad = [], 0
    for name, cls, build, expect in CASES:
        if A.only and name not in A.only.split(","):
            continue
        eq = build(Y, D, x)
        row = dict(name=name, cls=cls)
        outs = {}
        for on in (False, True):
            risch_native.set_enabled(on)
            ts = []
            for _ in range(A.reps):
                clear_caches()
                t = time.perf_counter()
                try:
                    sol = dsolve(eq, Y)
                    res = str(sol if not isinstance(sol, list) else [str(s) for s in sol])
                except Exception as e:  # noqa: BLE001
                    res = f"{type(e).__name__}: {str(e)[:150]}"
                ts.append(time.perf_counter() - t)
            outs[on] = res
            row["cpp" if on else "py"] = statistics.median(ts)
        risch_native.set_enabled(True)
        row["same"] = outs[False] == outs[True]
        if not row["same"]:
            bad += 1
            row["py_out"], row["cpp_out"] = outs[False][:300], outs[True][:300]
        rows.append(row)
        print(f"{name:22s} {cls:11s} py {row['py'] * 1e3:8.2f} ms  cpp {row['cpp'] * 1e3:8.2f} ms  "
              f"{'same' if row['same'] else 'DIFFERENT'}", flush=True)
    print(f"{len(rows)} cases, {bad} different; median py {statistics.median(r['py'] for r in rows) * 1e3:.2f} ms, "
          f"cpp {statistics.median(r['cpp'] for r in rows) * 1e3:.2f} ms")
    if A.out:
        Path(A.out).write_text(json.dumps(rows, indent=1))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
