"""Core plan wave 1 (C1a, C2, C8, C9) against Mathematica: same inputs, matched public operations.

    .venv/bin/python tests/benchmarks/core_wave1.py generate   # writes core_wave1_inputs.json
    .venv/bin/python tests/benchmarks/core_wave1.py run        # WolfSymb side -> core_wave1_wolfsymb.json
    (Mathematica side: core_wave1.wl through Wolfbook on the existing kernel -> core_wave1_mathematica.json)
    .venv/bin/python tests/benchmarks/core_wave1.py compare    # -> core_wave1_comparison.json and a table

Timing protocol as in physics_stage3.py: the first call, then five warmed batches calibrated to >= 50 ms
(at most 100 calls per batch); parsing the inputs is outside the timings. Each case carries a signature that
must agree between the systems (a value mod p, a value at a rational point, degrees or counts), so a fast
wrong answer cannot count as a win.
"""
from __future__ import annotations

import json
import os
import platform
import random
import statistics
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
INPUT = HERE / "core_wave1_inputs.json"
P = 1000000007


def _poly(rng, deg, var="x", lo=-99, hi=99, monic=False):
    cs = [rng.randint(lo, hi) for _ in range(deg + 1)]
    if monic:
        cs[deg] = 1
    if cs[deg] == 0:
        cs[deg] = 1
    return " + ".join(f"({c})*{var}^{k}" for k, c in enumerate(cs) if c)


def _mpoly(rng, deg, vars=("x", "y", "z"), terms=12):
    out = []
    for _ in range(terms):
        e = [rng.randint(0, deg) for _ in vars]
        while sum(e) > deg:
            e[rng.randrange(len(e))] -= 1
            e = [max(0, v) for v in e]
        out.append(f"({rng.randint(-20, 20) or 1})*" + "*".join(f"{v}^{k}" for v, k in zip(vars, e)))
    return " + ".join(out)


def _next_prime(n):
    from wolfsymb import next_prime
    return int(str(next_prime(n)))


def generate():
    rng = random.Random(20261026)
    cases = []

    def case(id, op, **kw):
        cases.append(dict(id=id, op=op, **kw))

    # C2 polynomial toolkit
    case("resultant-deg40", "resultant", f=_poly(rng, 40), g=_poly(rng, 40))
    case("discriminant-deg50", "discriminant", f=_poly(rng, 50))
    a, b, c = _mpoly(rng, 6), _mpoly(rng, 6), _mpoly(rng, 6)
    case("gcd-3var", "gcd", f=f"({a})*({b})", g=f"({a})*({c})")
    case("lcm-3var", "lcm", f=f"({a})*({b})", g=f"({a})*({c})")
    f1, f2, f3 = _poly(rng, 10, monic=True), _poly(rng, 10, monic=True), _poly(rng, 10, monic=True)
    case("squarefree-deg60", "sqfree", f=f"Expand(({f1})^3*({f2})^2*({f3}))")
    case("quotient-remainder-300/100", "divrem", f=_poly(rng, 300), g=_poly(rng, 100, monic=True))
    case("polynomial-reduce-groebner", "reduce", f=_mpoly(rng, 6),
         polys=["x^2 + y^2 + z^2 - 1", "x*y + y*z + z*x - 2", "x + y + z - 3*x*y*z"])
    case("root-intervals-deg60", "rootintervals", f=_poly(rng, 60))
    case("interpolating-60pts", "interp", data=[[i, rng.randint(-1000, 1000)] for i in range(60)])
    g6, h5 = _poly(rng, 6, lo=-9, hi=9), _poly(rng, 5, lo=-9, hi=9)
    case("decompose-6o5", "decompose", g=g6, h=h5)
    # C8 number theory
    ps = [_next_prime(rng.randrange(10**19, 10**20)) for _ in range(3)]
    case("factor-integer-60digits", "factorint", n=str(ps[0] * ps[1] * ps[2]))
    cands = [rng.randrange(10**299, 10**300) | 1 for _ in range(95)] + [_next_prime(rng.randrange(10**299, 10**300)) for _ in range(5)]
    case("primeq-100x300digits", "primeq", ns=[str(v) for v in cands])
    case("nextprime-10^200", "nextprime", n=str(10**200))
    case("primepi-10^9", "primepi", n=str(10**9))
    case("prime-10^7", "prime", n=str(10**7))
    smooth = 2**40 * 3**25 * 5**15 * 7**12 * 11**9 * 13**7 * 9973**3
    case("eulerphi-smooth", "eulerphi", n=str(smooth))
    case("powermod-big", "powermod", a="3", b=str(10**200 + 7), m=str(_next_prime(10**100)))
    case("divisors-count", "divisors", n=str(2**10 * 3**6 * 5**4 * 7**3 * 11**2 * 13 * 17 * 19))
    case("continued-fraction-sqrt", "cfrac", n=str(1000000007))
    # C1a algebraic numbers
    case("roots-deg9", "roots", f="x^9 - x^4 + 3*x + 1")
    case("minpoly-sum-4-sqrts", "minpoly", e="sqrt(2) + sqrt(3) + sqrt(5) + sqrt(7)",
         m="Sqrt[2] + Sqrt[3] + Sqrt[5] + Sqrt[7]")
    case("minpoly-2^(1/5)+3^(1/3)", "minpoly", e="2^(1/5) + 3^(1/3)", m="2^(1/5) + 3^(1/3)")
    case("rootreduce-deg15", "rootreduce")
    case("root-N-2000", "rootN")
    # C9 rewriting
    case("replace-repeated-trig-1000", "rewrite", n=1000)
    INPUT.write_text(json.dumps({"seed": 20261026, "cases": cases}, indent=1) + "\n")
    print(f"{len(cases)} cases -> {INPUT.name}")


# ------------------------------------------------------------------------------------------------ WolfSymb

def _frac(e):
    return Fraction(str(e).replace(" ", ""))


def _modp(e):
    v = _frac(e)
    return str(v.numerator * pow(v.denominator, -1, P) % P)


def _build(c):
    import wolfsymb as w
    from wolfsymb import polytools as pt, numbertheory as nt, algebraic as al
    from wolfsymb import rewrite as rw
    x, y, z = w.symbols("x y z")
    pa = w.parse
    at = {x: w.rational(1, 2), y: w.rational(1, 3), z: w.rational(1, 5)}
    at2 = {x: w.rational(2, 7), y: w.rational(3, 11), z: w.rational(5, 13)}
    op = c["op"]

    def ratio(e):  # normalisation-invariant value of a polynomial
        return str(_frac(w.substitute(e, at)) / _frac(w.substitute(e, at2)))

    if op == "resultant":
        f, g = pa(c["f"]), pa(c["g"])
        return (lambda: w.resultant(f, g, x)), _modp
    if op == "discriminant":
        f = pa(c["f"])
        return (lambda: w.discriminant(f, x)), _modp
    if op in ("gcd", "lcm"):
        f, g = pa(c["f"]), pa(c["g"])
        fn = pt.polynomial_gcd if op == "gcd" else pt.polynomial_lcm
        return (lambda: fn(f, g)), ratio
    if op == "sqfree":
        f = w.expand(pa(c["f"].replace("Expand(", "(")))

        def sig(r):
            pairs = []
            for fac, m in r[1]:
                d = w.degree(fac, x) if hasattr(w, "degree") else None
                if d:
                    pairs.append([int(str(d)), int(m)])
            return sorted(pairs)
        return (lambda: pt.factor_square_free(f, as_list=True)), sig
    if op == "divrem":
        f, g = pa(c["f"]), pa(c["g"])
        return (lambda: pt.polynomial_quotient_remainder(f, g, x)), \
            (lambda r: _modp(w.substitute(r[1], {x: w.number(2)})))
    if op == "reduce":
        f, polys = pa(c["f"]), [pa(s) for s in c["polys"]]
        return (lambda: pt.polynomial_reduce(f, polys, [x, y, z], groebner=True)), \
            (lambda r: str(_frac(w.substitute(r[1], at))))
    if op == "rootintervals":
        f = pa(c["f"])
        return (lambda: pt.root_intervals(f, x)), (lambda r: len(r))
    if op == "interp":
        data = [(w.number(a), w.number(b)) for a, b in c["data"]]
        return (lambda: pt.interpolating_polynomial(data, x)), \
            (lambda r: str(_frac(w.substitute(r, {x: w.rational(1, 2)}))))
    if op == "decompose":
        f = w.expand(w.substitute(pa(c["g"]), {x: pa(c["h"])}))
        return (lambda: pt.decompose(f, x)), (lambda r: [int(str(w.degree(p, x))) for p in r])
    if op == "factorint":
        n = int(c["n"])
        return (lambda: nt.factor_integer(n)), (lambda r: sorted(str(p[0]) for p in r))
    if op == "primeq":
        ns = [int(s) for s in c["ns"]]
        return (lambda: [nt.prime_q(v) for v in ns]), (lambda r: sum(1 for v in r if v is True or str(v) == "True"))
    if op == "nextprime":
        n = int(c["n"])
        return (lambda: nt.next_prime(n)), (lambda r: str(int(str(r)) % P))
    if op == "primepi":
        n = int(c["n"])
        return (lambda: nt.prime_pi(n)), (lambda r: str(r))
    if op == "prime":
        n = int(c["n"])
        return (lambda: nt.prime(n)), (lambda r: str(r))
    if op == "eulerphi":
        n = int(c["n"])
        return (lambda: nt.euler_phi(n)), (lambda r: str(int(str(r)) % P))
    if op == "powermod":
        a, b, m = int(c["a"]), int(c["b"]), int(c["m"])
        return (lambda: nt.power_mod(a, b, m)), (lambda r: str(int(str(r)) % P))
    if op == "divisors":
        n = int(c["n"])
        return (lambda: nt.divisors(n)), (lambda r: len(r))
    if op == "cfrac":
        n = int(c["n"])
        return (lambda: nt.continued_fraction(w.sqrt(w.number(n)))), (lambda r: len(r[1]))
    if op == "roots":
        f = pa(c["f"])
        return (lambda: al.roots(f, x)), (lambda r: len(r))
    if op == "minpoly":
        e = pa(c["e"])
        return (lambda: al.minimal_polynomial(e, x)), \
            (lambda r: [int(str(w.degree(r, x))), str(abs(_frac(w.substitute(r, {x: w.number(2)}))))])
    if op == "rootreduce":
        e = al.root(pa("x^5 - x + 1"), 1, x) + al.root(pa("x^3 - 2"), 1, x)
        return (lambda: al.root_reduce(e)), (lambda r: int(str(w.degree(al.minimal_polynomial(r, x), x))))
    if op == "rootN":
        r = al.root(pa("x^5 - x + 1"), 1, x)
        return (lambda: al.root_n(r, 2000)), (lambda v: str(v).lstrip("-").replace(".", "")[:40])
    if op == "rewrite":
        n = c["n"]
        xs = w.symbols(" ".join(f"u{i}" for i in range(n)))
        ys = w.symbols(" ".join(f"v{i}" for i in range(n)))
        e = w.add(*[w.sin(xs[i] + ys[i] + (xs[(i + 1) % n])) * (i + 1) for i in range(n)])
        a, b = rw.blank("a"), rw.blank("b")
        rule = rw.Rule(rw.call("sin", a + b), rw.call("sin", a) * rw.call("cos", b) + rw.call("cos", a) * rw.call("sin", b))

        def count_sin(r):
            seen, k = set(), [0]

            def walk(t):
                if t.kind in ("number", "symbol", "constant"):
                    return
                if t.kind == "call" and t.name == "sin":
                    k[0] += 1
                for s in t.args:
                    walk(s)
            walk(r)
            return k[0]
        return (lambda: rw.rewrite_fixpoint(e, [rule])), count_sin
    raise ValueError(op)


def _time(fn):
    t = time.perf_counter()
    v = fn()
    first = time.perf_counter() - t
    reps = 1
    while True:
        t = time.perf_counter()
        for _ in range(reps):
            fn()
        dt = time.perf_counter() - t
        if dt >= 0.05 or reps >= 100:
            break
        reps = min(100, 2 * reps)
    samples = []
    for _ in range(5):
        t = time.perf_counter()
        for _ in range(reps):
            fn()
        samples.append((time.perf_counter() - t) / reps)
    return v, first, samples, reps


def run(only=None):
    data = json.loads(INPUT.read_text())
    rows = []
    for c in data["cases"]:
        if only and c["id"] not in only:
            continue
        try:
            fn, sig = _build(c)
            v, first, samples, reps = _time(fn)
            rows.append(dict(id=c["id"], first_seconds=first, samples_seconds=samples,
                             median_seconds=statistics.median(samples), batch_repetitions=reps, signature=sig(v)))
        except Exception as e:  # recorded, never hidden
            rows.append(dict(id=c["id"], error=f"{type(e).__name__}: {str(e).splitlines()[0][:200]}"))
        r = rows[-1]
        print(f"{r['id']:32s} {r.get('median_seconds', float('nan')):10.6f}  {str(r.get('signature', r.get('error')))[:70]}")
    out = dict(schema="wolfsymb-core-wave1/1", system="WolfSymb", python=sys.version.split()[0],
               machine=platform.machine(), platform=platform.platform(), results=rows)
    (HERE / os.environ.get("WS_BENCH_OUT", "core_wave1_wolfsymb.json")).write_text(json.dumps(out, indent=1, default=str) + "\n")


def _norm(s):
    return json.dumps(s, sort_keys=True, default=str) if not isinstance(s, str) else s.replace(" ", "")


# Both systems cache these results after the first call (FLINT's prime tables, Mathematica's PrimePi/Prime and
# numericised Root), so warmed medians time a cache lookup: compare first calls instead.
FIRST_CALL = {"root-N-2000"}
# prime and primepi are compared on fresh arguments (core_wave1_fresh.py): Mathematica's frozen first calls (2 us,
# 2.6 ms) are warm-cache values, its mean over 20 fresh arguments near the benchmark argument is 43 us and 266 us.
FRESH = {"primepi-10^9", "prime-10^7"}


def compare():
    ws = {r["id"]: r for r in json.loads((HERE / os.environ.get("WS_BENCH_OUT", "core_wave1_wolfsymb.json")).read_text())["results"]}
    mm = {r["id"]: r for r in json.loads((HERE / "core_wave1_mathematica.json").read_text())["results"]}
    rows = []
    for id, a in ws.items():
        b = mm.get(id, {})
        ok = "error" not in a and "median_seconds" in b and not b.get("timeout")
        agree = ok and _norm(a["signature"]) == _norm(b.get("signature"))
        key = "first_seconds" if id in FIRST_CALL else "median_seconds"
        ratio = b[key] / a[key] if ok and a[key] > 0 else None
        if id in FRESH and ok:
            fm = json.loads((HERE / "core_wave1_fresh_mathematica.json").read_text())[id]["mean_seconds"]
            fw = json.loads((HERE / "core_wave1_fresh_wolfsymb.json").read_text())[id]["mean_seconds"]
            key, ratio = "fresh_mean_seconds", fm / fw
            a, b = dict(a, fresh_mean_seconds=fw), dict(b, fresh_mean_seconds=fm)
        rows.append(dict(id=id, timing=key, wolfsymb_s=a.get(key), mathematica_s=b.get(key),
                         speedup=ratio, signatures_agree=agree, wolfsymb_error=a.get("error"),
                         mathematica_timeout=b.get("timeout", False),
                         wolfsymb_signature=a.get("signature"), mathematica_signature=b.get("signature")))
    (HERE / "core_wave1_comparison.json").write_text(json.dumps(dict(results=rows), indent=1, default=str) + "\n")
    print(f"{'case':32s} {'WolfSymb s':>11s} {'Mathematica s':>13s} {'speedup':>8s}  agree")
    for r in rows:
        f = lambda v: f"{v:11.6f}" if isinstance(v, float) else f"{'—':>11s}"
        sp = f"{r['speedup']:8.2f}" if r["speedup"] else f"{'—':>8s}"
        print(f"{r['id']:32s} {f(r['wolfsymb_s'])} {f(r['mathematica_s']):>13s} {sp}  {r['signatures_agree']}"
              + (f"  WS error: {r['wolfsymb_error']}" if r["wolfsymb_error"] else ""))
    sp = [r["speedup"] for r in rows if r["speedup"] and r["signatures_agree"]]
    if sp:
        print(f"median speedup over {len(sp)} agreeing cases: {statistics.median(sp):.2f}x; "
              f"slower than Mathematica: {sum(1 for s in sp if s < 1)}")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "run"
    {"generate": generate, "run": lambda: run(set(sys.argv[2].split(",")) if len(sys.argv) > 2 else None),
     "compare": compare}[cmd]()
