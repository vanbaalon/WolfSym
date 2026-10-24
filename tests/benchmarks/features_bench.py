"""Trigonometric identities, indexed tensors and parametric solve against SymPy (and the
Mathematica program features_bench.wl).

    python -m tests.benchmarks.features_bench

WolfSymb: best of 20 runs; SymPy: best of 5 with its cache cleared before each run.
"""

import time

import sympy as sp
from sympy.core.cache import clear_cache

import wolfsymb as ws
from wolfsymb.tensor import (canonicalize_indices, index_space, riemann_symmetry, riemann_tensor, tensor_basis,
                             tensor_head)
from wolfsymb.trig import trig_expand, trig_reduce


def best(f, n=20, clear=False):
    b = float("inf")
    for _ in range(n):
        if clear:
            clear_cache()
        t = time.perf_counter()
        f()
        b = min(b, time.perf_counter() - t)
    return 1e3 * b


def trig_rows():
    X, Y = sp.symbols("x y")
    x, y = ws.symbols("x y")
    rows = [("expand cos(7x) + sin(5x + 3y)", best(lambda: trig_expand(ws.cos(7 * x) + ws.sin(5 * x + 3 * y))),
             best(lambda: sp.expand_trig(sp.cos(7 * X) + sp.sin(5 * X + 3 * Y)), 5, True)),
            ("reduce sin(x)^8 cos(y)^5", best(lambda: trig_reduce(ws.sin(x) ** 8 * ws.cos(y) ** 5)), None)]
    ids_ws = [(ws.sin(2 * x), 2 * ws.sin(x) * ws.cos(x)), (ws.cos(x + y), ws.cos(x) * ws.cos(y) - ws.sin(x) * ws.sin(y)),
              (ws.cos(3 * x), 4 * ws.cos(x) ** 3 - 3 * ws.cos(x)), (ws.sin(x) ** 4, (3 - 4 * ws.cos(2 * x) + ws.cos(4 * x)) / 8),
              (ws.tan(2 * x), 2 * ws.tan(x) / (1 - ws.tan(x) ** 2)), (ws.cosh(x) ** 2 - ws.sinh(x) ** 2, 1),
              (ws.sin(x) ** 6 + ws.cos(x) ** 6, 1 - 3 * ws.sin(x) ** 2 * ws.cos(x) ** 2),
              (ws.sin(5 * x), 16 * ws.sin(x) ** 5 - 20 * ws.sin(x) ** 3 + 5 * ws.sin(x)),
              (ws.tan(x + y), (ws.tan(x) + ws.tan(y)) / (1 - ws.tan(x) * ws.tan(y))),
              (ws.sin(x) * ws.sin(2 * x) * ws.sin(3 * x), (ws.sin(2 * x) + ws.sin(4 * x) - ws.sin(6 * x)) / 4)]
    ids_sp = [(sp.sympify(str(l).replace("^", "**")), sp.sympify(str(r).replace("^", "**"))) for l, r in ids_ws]
    t0 = time.perf_counter()
    ok_ws = sum(ws.equivalent(l, r) is True for l, r in ids_ws)
    t_ws = 1e3 * (time.perf_counter() - t0)
    clear_cache()
    t0 = time.perf_counter()
    ok_sp = sum(sp.simplify(l - r) == 0 for l, r in ids_sp)
    t_sp = 1e3 * (time.perf_counter() - t0)
    rows.append((f"10 identities proved (WolfSymb {ok_ws}/10, SymPy simplify {ok_sp}/10)", t_ws, t_sp))
    return rows


def tensor_rows():
    from sympy.tensor.tensor import TensorHead, TensorIndexType, TensorSymmetry, tensor_indices
    Lor = TensorIndexType("Lor", dim=4, dummy_name="L")
    a_, b_, c_, d_, e_, f_, g_, h_ = tensor_indices("a b c d e f g h", Lor)
    Rs = TensorHead("R", [Lor] * 4, TensorSymmetry.riemann())
    L = index_space("L", dim=4)
    a, b, c, d, e, f, g, h = L.indices("a b c d e f g h")
    R = tensor_head("R", [L] * 4, riemann_symmetry())
    cases = [("canonicalise R_abcd R^cdab", lambda: Rs(a_, b_, c_, d_) * Rs(-c_, -d_, -a_, -b_),
              lambda: R(a, b, c, d) * R(-c, -d, -a, -b)),
             ("canonicalise a cubic Riemann scalar", lambda: Rs(a_, b_, c_, d_) * Rs(-a_, e_, -c_, f_) * Rs(-b_, -e_, -d_, -f_),
              lambda: R(a, b, c, d) * R(-a, e, -c, f) * R(-b, -e, -d, -f)),
             ("canonicalise a quartic Riemann scalar",
              lambda: Rs(a_, b_, c_, d_) * Rs(-a_, e_, -c_, f_) * Rs(-b_, g_, -e_, h_) * Rs(-d_, -g_, -f_, -h_),
              lambda: R(a, b, c, d) * R(-a, e, -c, f) * R(-b, g, -e, h) * R(-d, -g, -f, -h))]
    rows = [(name, best(lambda: canonicalize_indices(w())), best(lambda: s().canon_bp(), 5, True)) for name, s, w in cases]
    for label, dim, products, weight in (("quartic Riemann scalars, generic D", ws.symbol("D"), 4, None),
                                         ("quartic Riemann scalars, D = 4", 4, 4, None),
                                         ("weight-6 curvature scalars with nabla", ws.symbol("D"), None, 6)):
        def run():
            # fresh heads each run: nothing is cached between runs
            Rm = riemann_tensor(index_space("L", dim=dim))
            return tensor_basis(Rm, weight=weight) if weight else tensor_basis([Rm] * products)
        n = len(run())
        rows.append((f"basis of {label} ({n})", best(run, 3), None))
    return rows


def solve_rows():
    x, y, a, b = ws.symbols("x y a b")

    def katsura(n, p):
        xs = ws.symbols(" ".join(f"x{i}" for i in range(n + 1)))
        eqs = [sum(xs[abs(l)] * xs[abs(m - l)] for l in range(-n, n + 1) if abs(m - l) <= n) - xs[m] for m in range(n)]
        eqs.append(sum(xs[abs(l)] for l in range(-n, n + 1)) - p)
        return eqs, list(xs)

    cases = [("solve circle and line with parameters", ([x ** 2 + y ** 2 - a, x - y - b], [x, y])),
             ("solve cubic with parameters", ([x ** 3 - a * x + b, y - x ** 2], [x, y])),
             ("solve katsura-3 with a parameter", katsura(3, a)), ("solve katsura-4 with a parameter", katsura(4, a))]
    return [(name, best(lambda: ws.solve(e, v).exact(), 3), None) for name, (e, v) in cases]


def main():
    print("| Task | WolfSymb | SymPy |")
    print("|---|---:|---:|")
    for name, t_ws, t_sp in trig_rows() + tensor_rows() + solve_rows():
        print(f"| {name} | {t_ws:.3f} ms | {'–' if t_sp is None else f'{t_sp:.3f} ms'} |", flush=True)


if __name__ == "__main__":
    main()
