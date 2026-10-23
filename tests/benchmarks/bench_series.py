"""Series benchmarks (V1 §7). Run: python tests/benchmarks/bench_series.py

MATHEMATICA holds the same computations for side-by-side timing.
"""

import statistics
import sys
import time

import wolfsymb as ws

x, u, a, g, eps = ws.symbols("x u alpha g eps")

MATHEMATICA = {
    "alpha_power_40": "Series[(1 + I/(2 u))^alpha, {u, Infinity, 40}];",
    "exp_sin_100": "Series[Exp[Sin[x]], {x, 0, 100}];",
    "exp_sin_400": "Series[Exp[Sin[x]], {x, 0, 400}];",
    "nested_50": "Series[Log[1 + Sin[x] + x^2]/Sqrt[1 + Tan[x]], {x, 0, 50}];",
    "gamma_eps_8": "Series[Gamma[1 + eps] Gamma[1 - eps]^2/Gamma[1 - 2 eps], {eps, 0, 8}];",
    "zhukovsky_20": "Series[(u + Sqrt[u^2 - 4 g^2])/(2 g), {u, Infinity, 20}];",
    "cancel_30": "Series[(Sin[Tan[x]] - Tan[Sin[x]])/x^7, {x, 0, 30}];",
    "limits": "{Limit[(Sin[Tan[x]] - Tan[Sin[x]])/x^7, x -> 0], Limit[x ((1 + 1/x)^x - E), x -> Infinity]};",
}

TASKS = {
    "alpha_power_40": lambda: ws.series((1 + ws.I / (2 * u)) ** a, u, ws.oo, 40),
    "exp_sin_100": lambda: ws.series(ws.exp(ws.sin(x)), x, 0, 100),
    "exp_sin_400": lambda: ws.series(ws.exp(ws.sin(x)), x, 0, 400),
    "nested_50": lambda: ws.series(ws.log(1 + ws.sin(x) + x**2) / ws.sqrt(1 + ws.tan(x)), x, 0, 50),
    "gamma_eps_8": lambda: ws.series(ws.gamma(1 + eps) * ws.gamma(1 - eps) ** 2 / ws.gamma(1 - 2 * eps), eps, 0, 8),
    "zhukovsky_20": lambda: ws.series((u + ws.sqrt(u**2 - 4 * g**2)) / (2 * g), u, ws.oo, 20),
    "cancel_30": lambda: ws.series((ws.sin(ws.tan(x)) - ws.tan(ws.sin(x))) / x**7, x, 0, 30),
    "limits": lambda: (ws.limit((ws.sin(ws.tan(x)) - ws.tan(ws.sin(x))) / x**7, x, 0),
                       ws.limit(x * ((1 + 1 / x) ** x - ws.E), x, ws.oo)),
}


def run(repeats=3):
    rows = []
    for name, task in TASKS.items():
        times = []
        for _ in range(repeats):
            t0 = time.perf_counter()
            task()
            times.append(time.perf_counter() - t0)
        rows.append((name, min(times)))
    return rows


if __name__ == "__main__":
    for name, seconds in run(int(sys.argv[1]) if len(sys.argv) > 1 else 3):
        print(f"{name:16s} {seconds * 1000:10.1f} ms")
