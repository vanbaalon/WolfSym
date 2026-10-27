"""Rewriting benchmark: the C++ engine (wolfsymb.rewrite) against patterns.py (the script's `e /. rule`).

Run: .venv/bin/python tests/benchmarks/rewrite_bench.py [N]

Three rule sets over large sums; each is timed with
  patterns.py   script._substitute (Python matcher, rules as the script's `/.` uses them),
  C++ (script)  rewrite with the same script rules (C++ matching, right-hand side evaluated by the interpreter),
  C++ (native)  rewrite with rules whose right-hand side is a template (everything in C++).
Results are checked for equality before timing. Best of 3 runs; times in milliseconds.
"""

import io
import sys
import time

import wolfsymb as w
from wolfsymb import script
from wolfsymb.rewrite import Rule, blank, call, rewrite, script_rules

N = int(sys.argv[1]) if len(sys.argv) > 1 else 400


def best(f, n=3):
    t = []
    for _ in range(n):
        t0 = time.perf_counter()
        r = f()
        t.append(time.perf_counter() - t0)
    return min(t) * 1000, r


def script_rule(text):
    it = script.run_text(f"r := {text}\n", out=io.StringIO())
    return it.lookup("r", it.env)


xs = [w.symbol(f"x{i}") for i in range(N)]
ys = [w.symbol(f"y{i}") for i in range(N)]
a, b, t = blank("a"), blank("b"), blank("t")

CASES = []

# 1. trig expansion over a large sum: sin(a + b) -> sin(a) cos(b) + cos(a) sin(b)
e1 = w.add(*[w.sin(xs[i] + ys[i]) * (i + 1) for i in range(N)])
CASES.append((f"trig expansion, sum of {N} sin(x_i + y_i)", e1,
              script_rule("sin(?a + ?b) -> sin(a) * cos(b) + cos(a) * sin(b)"),
              Rule(call("sin", a + b), call("sin", a) * call("cos", b) + call("cos", a) * call("sin", b))))

# 2. power reduction in nested products: sin(t)^2 -> 1 - cos(t)^2 (plus a rule that never fires)
e2 = w.add(*[w.sin(xs[i] * ys[i]) ** 2 * w.cos(xs[i]) + w.exp(ys[i]) for i in range(N)])
CASES.append((f"sin^2 -> 1 - cos^2, {N} terms with other structure", e2,
              [script_rule("sin(?t)^2 -> 1 - cos(t)^2"), script_rule("tan(?t) -> sin(t)/cos(t)")],
              [Rule(call("sin", t) ** 2, 1 - call("cos", t) ** 2), Rule(call("tan", t), call("sin", t) / call("cos", t))]))

# 3. a repeated-variable rule that mostly misses: g(a, a) -> a
g = w.function("g", 2)
e3 = w.add(*[g(xs[i], xs[i] if i % 10 == 0 else ys[i]) * w.sin(xs[i]) for i in range(N)])
CASES.append((f"repeated variable g(a, a) -> a, {N} terms, 10% hits", e3,
              script_rule("g(?a, ?a) -> a"), Rule(call("g", a, a), a)))

# 4. shared subterms: the same sum of sines repeated inside many different terms (DAG sharing)
base = w.add(*[w.sin(xs[i] + ys[i]) for i in range(40)])
e4 = w.add(*[base ** 2 * (i + 1) + xs[i] * base for i in range(N // 4)])
CASES.append((f"shared subterms, {N // 4} terms over one 40-term sum", e4,
              script_rule("sin(?a + ?b) -> sin(a) * cos(b) + cos(a) * sin(b)"),
              Rule(call("sin", a + b), call("sin", a) * call("cos", b) + call("cos", a) * call("sin", b))))


def main():
    print(f"{'case':58s} {'patterns.py':>12s} {'C++ script':>11s} {'C++ native':>11s} {'speedup':>8s} {'(native)':>9s}")
    for name, e, srule, nrule in CASES:
        srules = srule if isinstance(srule, list) else [srule]
        nrules = nrule if isinstance(nrule, list) else [nrule]
        eng = script_rules(srules)
        t_py, r_py = best(lambda: script._substitute(e, srules))
        t_cs, r_cs = best(lambda: rewrite(e, eng))
        t_cn, r_cn = best(lambda: rewrite(e, nrules))
        assert r_py == r_cs == r_cn, name
        print(f"{name:58s} {t_py:12.1f} {t_cs:11.1f} {t_cn:11.1f} {t_py / t_cs:7.1f}x {t_py / t_cn:8.1f}x")


if __name__ == "__main__":
    main()
