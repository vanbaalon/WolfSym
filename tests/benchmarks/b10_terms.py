"""B10 (PLAN-V4 §11): sums of 10^4 to 10^6 terms over atoms FLINT cannot hold. Step A1 of the open-items plan.

    .venv/bin/python tests/benchmarks/b10_terms.py [--max 1000000] [--json out.json]

Each case runs in a fresh process (so the peak resident memory is its own) and reports: terms of the result, wall
time, peak RSS above the interpreter's baseline, bytes per result term, and the output digest (api.digest) so that
later engines (term streams, A2) can be checked for identical results. A polynomial case of the same size over plain
symbols (the FLINT path) is the contrast. FORM is not compared here (no FORM binary on this machine); the FORM
comparison of polynomial expansion is in docs_external/benchmarks.md.

Cases (n is chosen so that the result has about N terms):
  product_f      (Σ_i f(i) x^i)(Σ_j g(j) y^j)                  N = n^2 distinct terms, function-head coefficients
  power_atoms    (1 + f(1) + ... + f(m))^p                      multinomial in function atoms
  mixed_atoms    (1 + x + log(x) + sin(y) + exp(z) + f(w))^p    mixed transcendental atoms
  rewrite_ff     Σ_i c_i f(i) x^i with f(i_) -> f(i) + g(i), then expand   term-by-term substitution (FORM's id)
  collect_x      collect(Σ_{i,j} f(i) g(j) x^((i+j) mod 50), x)  grouping a large sum
  poly_contrast  (Σ_i a_i x^i)(Σ_j b_j y^j) with symbols a_i, b_j  the same size through FLINT
"""

from __future__ import annotations

import argparse
import json
import math
import subprocess
import sys

CASES = ["product_f", "power_atoms", "mixed_atoms", "rewrite_ff", "collect_x", "poly_contrast"]


def _params(case: str, target: int):
    if case in ("product_f", "poly_contrast"):
        return {"n": max(2, round(math.sqrt(target)))}
    if case == "power_atoms":            # C(m + p, p) terms; p = 6
        m = 1
        while math.comb(m + 6, 6) < target:
            m += 1
        return {"m": m, "p": 6}
    if case == "mixed_atoms":            # 6 atoms: C(6 + p, p) terms
        p = 1
        while math.comb(6 + p, p) < target:
            p += 1
        return {"p": p}
    if case == "rewrite_ff":
        return {"n": max(2, target // 2)}
    if case == "collect_x":
        return {"n": max(2, round(math.sqrt(target)))}
    raise ValueError(case)


def run_case(case: str, prm: dict) -> dict:
    """Inside the child process."""
    import resource
    import time
    from wolfsymb import api
    from wolfsymb.rewrite import Rule, blank, call, rewrite

    def rss():
        r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return r if sys.platform == "darwin" else r * 1024

    x, y, z, w = (api.symbol(s) for s in "xyzw")
    if prm.get("engine") == "stream":
        from wolfsymb import _core
        expand = lambda e: _core.stream_expand(e)[0]      # noqa: E731 - the A2 term-stream engine
    else:
        expand = api.expand
    f = api.function("f", 1)
    g = api.function("g", 1)
    base = rss()
    t0 = time.perf_counter()
    guard = api.memory_limit(int(prm.get("limit_gb", 8) * 2 ** 30))   # stop before the machine swaps
    guard.__enter__()
    if case == "product_f":
        n = prm["n"]
        a = api.add(*[f(api.number(i)) * x ** i for i in range(n)])
        b = api.add(*[g(api.number(j)) * y ** j for j in range(n)])
        out = expand(a * b)
    elif case == "poly_contrast":
        n = prm["n"]
        a = api.add(*[api.symbol(f"a{i}") * x ** i for i in range(n)])
        b = api.add(*[api.symbol(f"b{j}") * y ** j for j in range(n)])
        out = expand(a * b)
    elif case == "power_atoms":
        s = api.add(api.number(1), *[f(api.number(i)) for i in range(1, prm["m"] + 1)])
        out = expand(s ** prm["p"])
    elif case == "mixed_atoms":
        s = api.parse("1 + x + log(x) + sin(y) + exp(z) + f(w)")
        out = expand(s ** prm["p"])
    elif case == "rewrite_ff":
        n = prm["n"]
        s = api.add(*[api.number(i + 1) * f(api.number(i)) * x ** (i % 97) for i in range(n)])
        i_ = blank("i")
        r = rewrite(s, [Rule(call("f", i_), call("f", i_) + call("g", i_))])
        out = expand(r)
    elif case == "collect_x":
        n = prm["n"]
        s = api.add(*[f(api.number(i)) * g(api.number(j)) * x ** ((i + j) % 50) for i in range(n) for j in range(n)])
        out = api.collect(s, [x])
    else:
        raise ValueError(case)
    guard.__exit__(None, None, None)
    dt = time.perf_counter() - t0
    peak = rss() - base
    terms = api.term_count(out) if case != "collect_x" else sum(api.term_count(t) for t in api.terms(out, 0, 10 ** 9))
    return {"case": case, "params": prm, "terms": terms, "seconds": round(dt, 4), "peak_mb": round(peak / 2 ** 20, 1),
            "bytes_per_term": round(peak / max(terms, 1)), "digest": api.digest(out)[:16]}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--max", type=int, default=1_000_000)
    ap.add_argument("--json")
    ap.add_argument("--cases", default=",".join(CASES))
    ap.add_argument("--timeout", type=float, default=900)
    ap.add_argument("--engine", choices=["kernel", "stream", "both"], default="kernel",
                    help="expand() as it is, the A2 term-stream engine, or both (same digests expected)")
    ap.add_argument("--child", nargs=2, metavar=("CASE", "PARAMS"), help=argparse.SUPPRESS)
    a = ap.parse_args(argv)
    if a.child:
        print(json.dumps(run_case(a.child[0], json.loads(a.child[1]))))
        return
    rows = []
    sizes = [s for s in (10_000, 100_000, 1_000_000, 10_000_000) if s <= a.max]
    print(f"{'case/engine':16s} {'target':>9s} {'terms':>9s} {'seconds':>9s} {'peak MB':>9s} {'B/term':>8s}  digest")
    engines = ["kernel", "stream"] if a.engine == "both" else [a.engine]
    for case in a.cases.split(","):
        for target in sizes:
          for engine in engines:
            if engine == "stream" and case == "collect_x":
                continue
            prm = dict(_params(case, target), engine=engine)
            try:
                p = subprocess.run([sys.executable, __file__, "--child", case, json.dumps(prm)], capture_output=True,
                                   text=True, timeout=a.timeout)
                if p.returncode == 0:
                    row = json.loads(p.stdout.strip().splitlines()[-1])
                else:
                    err = (p.stderr.strip().splitlines() or [f"killed (signal {-p.returncode})"])[-1]
                    row = {"case": case, "params": prm, "error": err[:200]}
            except subprocess.TimeoutExpired:
                row = {"case": case, "params": prm, "error": f"timeout {a.timeout} s"}
            row["target"] = target
            rows.append(row)
            label = f"{case}/{engine[0]}"
            if "error" in row:
                print(f"{label:16s} {target:9d}  {row['error']}")
            else:
                print(f"{label:16s} {target:9d} {row['terms']:9d} {row['seconds']:9.3f} {row['peak_mb']:9.1f} "
                      f"{row['bytes_per_term']:8d}  {row['digest']}", flush=True)
    if a.json:
        with open(a.json, "w") as fh:
            json.dump(rows, fh, indent=1)


if __name__ == "__main__":
    main()
