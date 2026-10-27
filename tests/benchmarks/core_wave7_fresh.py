"""Fresh-argument timings for the cache-prone rows of core_wave7 (Mathematica answers a repeated identical input in
tens of microseconds: Sum, Inverse, Det, N of special functions): the mean over 20 distinct inputs, each timed on its
first call (the integer j enters the summand, a matrix entry or an argument, so a constant factor cannot be taken out of a cached core), so neither system answers from a cache.

    .venv/bin/python tests/benchmarks/core_wave7_fresh.py     # WolfSymb side -> core_wave7_fresh_wolfsymb.json
    .venv/bin/python tests/benchmarks/core_wave7_fresh.py compare
Mathematica side: core_wave7_fresh.wl (same templates), frozen in core_wave7_fresh_mathematica.json (mean seconds per call).
"""
import json
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
# id -> (op, WolfSymb template with {j}, extra)
CASES = {
    "fresh-sum-binomial(n,k)binomial(j+3,k)": ("sum", "binomial(n,k)*binomial({j}+3,k)", ("0", "n")),
    "fresh-sum-(k+j)^4": ("sum", "(k+{j})^4", ("1", "n")),
    "fresh-sum-1/((k+j)(k+j+1)(k+j+2))": ("sum", "1/((k+{j})*(k+{j}+1)*(k+{j}+2))", ("1", "n")),
    "fresh-sum-1/binomial(2k+j,k)-oo": ("sum", "1/binomial(2*k+{j},k)", ("1", "oo")),
    "fresh-inverse-3x3-symbolic": ("inverse", [["a", "b", "{j}"], ["1", "a", "b"], ["0", "1", "a"]], None),
    "fresh-det-5x5-symbolic": ("det", [[f"{(i * l) % 5 + 1} + x*{(i + l) % 3} + {{j}}*{i}" for l in range(5)] for i in range(5)], None),
    "fresh-N30-besselJ": ("N", "besselJ(0, 9/({j}+3))", None),
    "fresh-N30-airyAi": ("N", "airyAi({j}+1/3)", None),
    "fresh-N30-polylog": ("N", "polyLog(2, 1/({j}+3))", None),
    "fresh-N30-hyp2f1": ("N", "hypergeometric2F1(1/2, 1/3, 5/4, 1/({j}+3))", None),
    "fresh-N30-zeta": ("N", "zeta(({j}+5)/3)", None),
    "fresh-N30-erf": ("N", "erf(({j}+1)/7)", None),
    "fresh-D-besselJ": ("diff", "besselJ(2, x^2 + {j})", None),
    "fresh-together-3var": ("together", "1/(x-y) + 1/(y-z) + 1/(z-x) + x/(x*y+z) - y/(x+{j}+y*z)", None),
    "fresh-apart-param": ("apart", "1/((x^2-a^2)*(x^2-b^2)*(x+{j}))", None),
    "fresh-solve-linear-2x2": ("solve", ["a*x+y-{j}", "x+b*y-2"], None),
    "fresh-solve-x^2+a*x+b": ("solve1", "x^2+a*x+b+{j}", None),
    "fresh-groebner-circle-hyperbola": ("groebner", ["x^2 + y^2 - {j} - 1", "x*y - 1/2"], None),
}


def build(w, op, tmpl, extra, j):
    from wolfsymb import script, summation
    pa = w.parse
    S = {n: w.symbols(n)[0] for n in ("x", "y", "z", "a", "b", "k", "n")}
    if op == "sum":
        e = pa(tmpl.format(j=j))
        hi = w.oo if extra[1] == "oo" else pa(extra[1])
        return lambda: summation.closed_sum(e, S["k"], pa(extra[0]), hi)
    if op in ("inverse", "det"):
        m = [[pa(s.replace("{j}", str(j))) for s in row] for row in tmpl]
        return (lambda: w.matrix_inverse(m)) if op == "inverse" else (lambda: w.matrix_det(m))
    if op == "N":
        e = pa(tmpl.format(j=j))
        return lambda: script._numeric_or_symbolic(e, 30)
    if op == "diff":
        e = pa(tmpl.format(j=j))
        return lambda: w.diff(e, S["x"])
    if op == "together":
        e = pa(tmpl.format(j=j))
        return lambda: w.together(e)
    if op == "apart":
        e = pa(tmpl.format(j=j))
        return lambda: w.apart(e, S["x"])
    if op == "solve":
        eqs = [pa(s.format(j=j)) for s in tmpl]
        return lambda: w.solve(eqs, [S["x"], S["y"]]).exact()
    if op == "solve1":
        eqs = [pa(tmpl.format(j=j))]
        return lambda: w.solve(eqs, [S["x"]]).exact()
    if op == "groebner":
        ps = [pa(s.format(j=j)) for s in tmpl]
        return lambda: w.groebner_basis(ps, [S["x"], S["y"]], "lex")
    raise ValueError(op)


def run():
    warnings.simplefilter("ignore")
    import wolfsymb as w
    out = {}
    for id, (op, tmpl, extra) in CASES.items():
        fns = [build(w, op, tmpl, extra, j) for j in range(20)]
        try:
            fns[0]()                                   # imports and lazy tables, as the Mathematica side does too
            t = time.perf_counter()
            for fn in fns[1:]:
                fn()
            out[id] = dict(mean_seconds=(time.perf_counter() - t) / (len(fns) - 1))
        except Exception as e:  # recorded, never hidden
            out[id] = dict(error=f"{type(e).__name__}: {str(e).splitlines()[0][:150]}")
        print(f"{id:40s} {out[id].get('mean_seconds', float('nan')) * 1e6:10.1f} us {out[id].get('error', '')}", flush=True)
    (HERE / "core_wave7_fresh_wolfsymb.json").write_text(json.dumps(out, indent=1) + "\n")


def compare():
    ws = json.loads((HERE / "core_wave7_fresh_wolfsymb.json").read_text())
    mm = json.loads((HERE / "core_wave7_fresh_mathematica.json").read_text())
    print(f"{'case':40s} {'WolfSymb us':>12s} {'Mathematica us':>15s} {'speedup':>8s}")
    for id, a in ws.items():
        b = mm.get(id, {})
        if "mean_seconds" in a and "mean_seconds" in b:
            print(f"{id:40s} {a['mean_seconds'] * 1e6:12.1f} {b['mean_seconds'] * 1e6:15.1f} {b['mean_seconds'] / a['mean_seconds']:8.2f}")
        else:
            print(f"{id:40s} {'-':>12s} {b.get('mean_seconds', 0) * 1e6:15.1f} {'-':>8s} {a.get('error', '')}")


if __name__ == "__main__":
    compare() if sys.argv[1:] == ["compare"] else run()
