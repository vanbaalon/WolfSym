"""Fresh-argument timings for the cached rows of core_wave1 (prime-10^7, primepi-10^9): the mean over 20 distinct
arguments near the benchmark argument, so neither system can answer from a cache of the benchmark argument itself.

    .venv/bin/python tests/benchmarks/core_wave1_fresh.py     # WolfSymb side -> core_wave1_fresh_wolfsymb.json
Mathematica side (Wolfbook, same arguments), frozen in core_wave1_fresh_mathematica.json (mean seconds per call):
    Table[Prime[10^7 + 1000 k + 7], {k, 1, 20}]   PrimePi[10^9 + 1013 k + 5]
"""
import json
import time
from pathlib import Path

from wolfsymb import numbertheory as nt

HERE = Path(__file__).resolve().parent
CASES = {
    "prime-10^7": (nt.prime, [10**7 + 1000 * k + 7 for k in range(1, 21)]),
    "primepi-10^9": (nt.prime_pi, [10**9 + 1013 * k + 5 for k in range(1, 21)]),
}


def main():
    out = {}
    for id, (fn, args) in CASES.items():
        runs = []
        for _ in range(5):
            t = time.perf_counter()
            for a in args:
                fn(a)
            runs.append((time.perf_counter() - t) / len(args))
        out[id] = dict(mean_seconds=sorted(runs)[len(runs) // 2], runs=runs)
        print(id, f"{out[id]['mean_seconds'] * 1e6:.1f} us")
    (HERE / "core_wave1_fresh_wolfsymb.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
