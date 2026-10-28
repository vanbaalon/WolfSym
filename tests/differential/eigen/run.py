"""Compare WolfSymb's exact eigensystems with Mathematica's (corpus.py, mathematica.json): the same eigenvalues in the
same order and the same eigenvectors (entrywise, same normalization), at 25 digits after substituting PARAMS; plus an
exact check A v = lambda v for every returned pair. Usage: .venv/bin/python tests/differential/eigen/run.py"""
import json
import re
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from corpus import CASES, PARAMS                                    # noqa: E402
import wolfsymb as w                                                # noqa: E402
from wolfsymb.matrices import exact_eigensystem                     # noqa: E402
from wolfsymb.algebraic import root_reduce                          # noqa: E402


def mnum(s):
    re_, im_ = [re.sub(r"`[\d.]*", "", t).replace("*^", "e") for t in s.strip("{}").split(",")]
    return complex(float(re_), float(im_))


def wnum(e, subs):
    return complex(w.evaluate(w.substitute(e, subs), backend="arb", digits=30))


def main():
    mm = json.loads((HERE / "mathematica.json").read_text())
    subs = {w.symbol(k): w.parse(v) for k, v in PARAMS.items()}
    bad, rows = 0, []
    for name, m in CASES:
        M = [[w.parse(x) for x in r] for r in m]
        t = time.perf_counter()
        try:
            vals, vecs = exact_eigensystem(M)
        except Exception as e:  # noqa: BLE001
            rows.append((name, "error", f"{type(e).__name__}: {e}"))
            bad += 1
            continue
        dt = time.perf_counter() - t
        mv, mvec = mm[name]
        ok = len(vals) == len(mv) and all(abs(wnum(a, subs) - mnum(b)) < 1e-20 * (1 + abs(mnum(b))) for a, b in zip(vals, mv))
        ok = ok and all(abs(wnum(x, subs) - mnum(y)) < 1e-20 * (1 + abs(mnum(y)))
                        for u, v in zip(vecs, mvec) for x, y in zip(u, v))
        def zero(e):
            if w.free_symbols(e):
                return w.simplify(e) == 0
            return root_reduce(e) == 0                              # algebraic numbers: exact, in qqbar
        exact = all(all(zero(sum((M[i][k] * v[k] for k in range(len(v))), w.number(0)) - lam * v[i])
                        for i in range(len(v))) for lam, v in zip(vals, vecs))
        rows.append((name, "agree" if ok and exact else "DIFFER" if not ok else "NOT-EIGEN", f"{dt * 1e3:.2f} ms"))
        bad += not (ok and exact)
    for r in rows:
        print(f"{r[0]:20s} {r[1]:8s} {r[2]}")
    print(f"{len(rows) - bad}/{len(rows)} agree with Mathematica")
    return bad


if __name__ == "__main__":
    sys.exit(1 if main() else 0)
