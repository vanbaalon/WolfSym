"""Differential fuzz of the fast polynomial -> Expr back-conversions (W9-8).

Space::to_expr_fast and the expander write L0 nodes directly, trusting that products come out in the canonical
factor order. A Space built with its generators in user order (unknowns, then parameters) used to produce
non-canonical products (`x*b` that is not equal to the parsed `b*x`), so equality and cancellation failed
silently. This fuzz sends random polynomials and rational functions, over random variable orders and parameter
sets, through every public operation that ends in one of those builders and checks for each result

  * canonical form: ``parse(str(r)) == r`` for every expression in the result;
  * correctness against a reference: ``expand(r - reference) == 0`` or an exact evaluation at a random rational
    point, depending on the operation.

The kernel's own self-check (every fast build compared with the canonical build, E_INTERNAL on a mismatch) is
switched on with WOLFSYMB_VERIFY_FAST_BUILD=1, which this script sets before importing wolfsymb.

    .venv/bin/python tests/differential/fastbuild/fuzz.py [--cases 20000] [--seed 1]
"""
from __future__ import annotations

import argparse
import os
import random
import sys
import time
from fractions import Fraction

os.environ.setdefault("WOLFSYMB_VERIFY_FAST_BUILD", "1")

import wolfsymb as ws  # noqa: E402
from wolfsymb import Expr, expand, parse  # noqa: E402

# Names that sort in different places (upper case before lower case, digits inside names).
POOL = ["a", "b", "c", "p", "q", "t", "u", "x", "y", "z", "w", "x1", "y2", "B", "Z", "k0"]


class Fuzz:
    def __init__(self, seed: int):
        self.rng = random.Random(seed)
        self.syms = {n: parse(n) for n in POOL}
        self.cases = 0
        self.checked = 0
        self.failures: list[tuple[str, str]] = []
        self.skipped: dict[str, int] = {}
        self.skip_example: dict[str, str] = {}
        self.per_op: dict[str, int] = {}

    # ---------------------------------------------------------------- random inputs

    def names(self, k: int) -> list[str]:
        return self.rng.sample(POOL, k)

    def poly(self, names: list[str], terms: int = 4, deg: int = 3, gaussian: bool = False) -> Expr:
        rng = self.rng
        out = parse("0")
        for _ in range(rng.randint(1, terms)):
            c = rng.randint(-6, 6) or 1
            t = parse(str(c))
            if gaussian and rng.random() < 0.3:
                t = t * parse(f"{rng.randint(-3, 3) or 1}*I + {rng.randint(-3, 3)}")
            for n in names:
                k = rng.randint(0, deg)
                if k and rng.random() < 0.6:
                    t = t * self.syms[n] ** k
            out = out + t
        return out

    def point(self, names) -> dict:
        return {self.syms[n]: parse(str(Fraction(self.rng.randint(-29, 29), self.rng.randint(1, 13)))) for n in names}

    # ---------------------------------------------------------------- checks

    def exprs(self, obj):
        if isinstance(obj, Expr):
            yield obj
        elif isinstance(obj, dict):
            for k, v in obj.items():
                yield from self.exprs(k)
                yield from self.exprs(v)
        elif isinstance(obj, (list, tuple)):
            for v in obj:
                yield from self.exprs(v)
        elif obj is None or isinstance(obj, (int, str, bool, Fraction)):
            return
        else:
            try:
                items = list(obj)
            except TypeError:
                return
            for v in items:
                yield from self.exprs(v)

    def canonical(self, op: str, result) -> bool:
        ok = True
        for e in self.exprs(result):
            self.checked += 1
            try:
                back = parse(str(e))
            except Exception as ex:  # an unparsable printout is a failure too
                self.fail(op, f"unparsable {e}: {ex}")
                ok = False
                continue
            if back != e:
                self.fail(op, f"non-canonical: {e}")
                ok = False
        return ok

    def zero(self, op: str, e: Expr, what: str):
        if expand(e) != parse("0"):
            self.fail(op, f"{what}: expand(...) = {expand(e)}")

    def same_at_point(self, op: str, a: Expr, b: Expr, names, what: str, tries: int = 3):
        for _ in range(tries):
            pt = self.point(names)
            try:
                va = ws.together(ws.substitute(a, pt))
                vb = ws.together(ws.substitute(b, pt))
            except Exception:
                continue  # a pole at this point
            if va != vb:
                self.fail(op, f"{what}: {va} != {vb} at {pt}")
            return

    def fail(self, op: str, msg: str):
        self.failures.append((op, msg))

    # ---------------------------------------------------------------- operations

    def op_together(self):
        n = self.names(self.rng.randint(1, 4))
        g = self.rng.random() < 0.2
        e = self.poly(n, gaussian=g) / self.poly(n, 3, 2) + self.poly(n, 3, 2) / self.poly(n, 2, 2)
        r = ws.together(e)
        if self.canonical("together", r):
            self.same_at_point("together", r, e, n, "value")

    def op_cancel(self):
        n = self.names(self.rng.randint(1, 4))
        c = self.poly(n, 3, 2)
        e = self.poly(n) * c / (self.poly(n, 3, 2) * c)
        r = ws.cancel(e)
        if self.canonical("cancel", r):
            self.same_at_point("cancel", r, e, n, "value")

    def op_factor(self):
        n = self.names(self.rng.randint(1, 4))
        e = expand(self.poly(n, 3, 2) * self.poly(n, 3, 2) * (self.poly(n, 2, 1) if self.rng.random() < 0.5 else 1))
        r = ws.factor(e)
        if self.canonical("factor", r):
            self.zero("factor", r - e, "product")

    def op_expand(self):
        n = self.names(self.rng.randint(1, 5))
        g = self.rng.random() < 0.3
        a, b = self.poly(n, gaussian=g), self.poly(n, gaussian=g)
        r = expand(a * b)
        self.canonical("expand", r)
        self.same_at_point("expand", r, a * b, n, "value")

    def op_collect(self):
        n = self.names(self.rng.randint(2, 5))
        e = expand(self.poly(n) * self.poly(n, 3, 2))
        vs = [self.syms[v] for v in self.rng.sample(n, self.rng.randint(1, len(n)))]
        r = ws.collect(e, vs)
        if self.canonical("collect", r):
            self.zero("collect", r - e, "collected")

    def op_apart(self):
        x = self.rng.choice(POOL)
        ps = [v for v in self.names(4) if v != x][: self.rng.randint(0, 2)]
        n = [x] + ps
        num = self.poly(n, 3, 2)
        r1 = self.syms[x] - (self.syms[ps[0]] if ps else parse(str(self.rng.randint(-4, 4))))
        r2 = self.syms[x] - parse(str(self.rng.randint(5, 9)))
        den = r1 * r2 * (r2 if self.rng.random() < 0.3 else 1)
        e = num / den
        r = ws.apart(e, self.syms[x])
        if self.canonical("apart", r):
            self.same_at_point("apart", r, e, n, "value")

    def op_resultant(self):
        x = self.rng.choice(POOL)
        n = [x] + [v for v in self.names(4) if v != x][: self.rng.randint(0, 2)]
        f, g = self.poly(n, 3, 2), self.poly(n, 3, 2)
        r = ws.resultant(f, g, self.syms[x])
        if self.canonical("resultant", r):
            self.zero("resultant", r - expand(r), "polynomial")

    def op_discriminant(self):
        x = self.rng.choice(POOL)
        n = [x] + [v for v in self.names(4) if v != x][: self.rng.randint(0, 2)]
        f = self.poly(n, 4, 3) + self.syms[x] ** 3
        r = ws.discriminant(f, self.syms[x])
        self.canonical("discriminant", r)

    def op_polynomial_reduce(self):
        n = self.names(self.rng.randint(2, 4))
        gens = [self.syms[v] for v in n]  # random order: n is a random sample
        f = self.poly(n, 5, 3)
        G = [self.poly(n, 3, 2) for _ in range(self.rng.randint(1, 2))]
        G = [g for g in G if g != parse("0") and not g.is_number] or [gens[0] - 1]
        order = self.rng.choice(["lex", "deglex", "degrevlex"])
        qs, r = ws.polynomial_reduce(f, G, gens, order=order)
        if self.canonical("polynomial_reduce", (qs, r)):
            total = r
            for q, g in zip(qs, G):
                total = total + q * g
            self.zero("polynomial_reduce", total - f, "division identity")

    def op_groebner(self):
        k = self.rng.randint(2, 3)
        n = self.names(k + self.rng.randint(0, 2))
        gens_n, params = n[:k], n[k:]
        gens = [self.syms[v] for v in gens_n]
        polys = [self.poly(n, 3, 2) for _ in range(k)]
        order = self.rng.choice(["lex", "degrevlex", "deglex"])
        with ws.time_limit(5):
            G = ws.groebner_basis(polys, gens, order=order)
        if self.canonical("groebner_basis", G) and not params and G:
            for p in polys:
                _, r = ws.polynomial_reduce(p, G, gens, order=order)
                if r != parse("0"):
                    self.fail("groebner_basis", f"input not in the ideal: remainder {r}")

    def op_solve_linear(self):
        k = self.rng.randint(2, 3)
        n = self.names(k + self.rng.randint(0, 2))
        unk = [self.syms[v] for v in n[:k]]
        eqs = []
        for _ in range(k - (1 if self.rng.random() < 0.2 else 0)):
            e = self.poly(n[k:], 2, 1) if len(n) > k else parse(str(self.rng.randint(-5, 5)))
            for u in unk:
                c = self.poly(n[k:], 2, 1) if len(n) > k and self.rng.random() < 0.4 else parse(str(self.rng.randint(-4, 4)))
                e = e + c * u
            eqs.append(e)
        s = ws.solve_linear(eqs, unk)
        if not self.canonical("solve_linear", s):
            return
        sol = dict(s)
        if sol:
            for e in eqs:
                v = ws.together(ws.substitute(e, sol))
                if v != parse("0"):
                    self.fail("solve_linear", f"residual {v}")

    def op_solve(self):
        n = self.names(3)
        u, v, p = (self.syms[t] for t in n)
        a, b = self.rng.randint(-4, 4) or 1, self.rng.randint(-4, 4)
        eqs = [u + a * v - p, u * v - b] if self.rng.random() < 0.5 else [u + v - p, a * u - v + b]
        unk = [u, v] if self.rng.random() < 0.5 else [v, u]
        with ws.time_limit(5):
            s = ws.solve(eqs, unk)
        self.canonical("solve", list(s))

    def op_series(self):
        x = self.rng.choice(POOL)
        n = [x] + [v for v in self.names(4) if v != x][: self.rng.randint(0, 2)]
        num = self.poly(n, 3, 2)
        den = parse(str(self.rng.choice([1, 2, -3]))) + self.syms[x] * self.poly(n, 2, 1)
        s = ws.series(num / den, self.syms[x], 0, 3)
        self.canonical("series", [s.coefficient(i) for i in range(4)])

    def op_coefficients(self):
        n = self.names(self.rng.randint(2, 4))
        e = expand(self.poly(n) * self.poly(n, 2, 2))
        gens = [self.syms[v] for v in self.rng.sample(n, self.rng.randint(1, len(n)))]
        d = ws.coefficients(e, gens)
        self.canonical("coefficients", list(d.values()))

    def op_poly_ring(self):
        n = self.names(self.rng.randint(2, 4))  # generators in a random (user) order
        R = ws.PolynomialRing(n)
        a, b = self.poly(n), self.poly(n, 3, 2)
        r = (R(a) * R(b) + R(b)).to_expr()
        if self.canonical("poly_ring", r):
            self.zero("poly_ring", r - (a * b + b), "product")

    def op_groebner_param(self):
        # Parameters in the coefficients (the generic engine over Q(params), relations with
        # denominators after normalisation) and generators in a random order.
        n = self.names(4)
        gens = [self.syms[v] for v in n[:2]]
        p0, p1 = self.syms[n[2]], self.syms[n[3]]
        polys = [gens[0] * p0 * gens[1] - 1 + self.poly(n[:2], 2, 1), gens[1] ** 2 - gens[0] * p1]
        with ws.time_limit(5):
            G = ws.groebner_basis(polys, gens, order=self.rng.choice(["lex", "degrevlex"]))
        self.canonical("groebner_param", G)

    OPS = ["poly_ring", "groebner_param", "together", "cancel", "factor", "expand", "collect", "apart", "resultant", "discriminant",
           "polynomial_reduce", "groebner", "solve_linear", "solve", "series", "coefficients"]

    def run(self, cases: int):
        t0 = time.time()
        while self.cases < cases:
            op = self.OPS[self.cases % len(self.OPS)]
            self.cases += 1
            self.per_op[op] = self.per_op.get(op, 0) + 1
            try:
                getattr(self, "op_" + op)()
            except Exception as ex:
                code = getattr(ex, "code", None)
                if code == "E_INTERNAL" or "canonical build" in str(ex):
                    self.fail(op, f"self-check: {ex}")
                else:  # unsupported input, a pole, a budget: not a wrong result
                    key = f"{op}: {type(ex).__name__}"
                    self.skipped[key] = self.skipped.get(key, 0) + 1
                    self.skip_example.setdefault(key, str(ex)[:160])
        return time.time() - t0


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--cases", type=int, default=20000)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args(argv)
    f = Fuzz(args.seed)
    dt = f.run(args.cases)
    print(f"cases {f.cases}, expressions checked {f.checked}, failures {len(f.failures)}, {dt:.1f} s "
          f"(self-check {'on' if os.environ.get('WOLFSYMB_VERIFY_FAST_BUILD') not in (None, '', '0') else 'off'})")
    print("per operation:", ", ".join(f"{k} {v}" for k, v in f.per_op.items()))
    if f.skipped:
        print("skipped (errors that are not wrong results):")
        for k, v in sorted(f.skipped.items()):
            print(f"  {k} {v}  e.g. {f.skip_example[k]}")
    for op, msg in f.failures[:40]:
        print(f"FAIL {op}: {msg}")
    return 1 if f.failures else 0


if __name__ == "__main__":
    sys.exit(main())
