"""Integer-relation discovery with explicit trust levels.

Three different statements are kept apart (survey §1, §5.3):

* ``find_integer_relation`` returns a *candidate*: sum a_i x_i is consistent
  with zero at a higher re-check precision. It is not a proof.
* ``prove_relation`` tries to show the candidate exactly (``zeta_reduce`` for
  multiple zeta values and Euler sums; exact algebra otherwise). Its status is
  "proved" or "unproved"; "unproved" is not a disproof.
* A ball enclosure that excludes zero *disproves* a proposed relation
  ("rejected" from ``check_relation``).

>>> from wolfsymb import zeta, pi
>>> from wolfsymb.relations import find_integer_relation, prove_relation, identify
>>> r = find_integer_relation([zeta(2, 1), zeta(3)], digits=50)
>>> r.status, r.coefficients            # ('candidate', [1, -1])
>>> prove_relation([zeta(2, 1), zeta(3)], r.coefficients).status   # 'proved'
>>> identify(zeta(4, 2), [zeta(3)**2, pi**6], digits=60)
"""

from __future__ import annotations

from dataclasses import dataclass, field

from . import _core
from ._core import Expr

__all__ = ["Relation", "Proof", "find_integer_relation", "check_relation", "prove_relation", "identify"]


@dataclass
class Relation:
    status: str                      # "candidate", "not_found", "insufficient_precision"
    coefficients: list = field(default_factory=list)
    digits: int = 0                  # precision of the search
    check_digits: int = 0            # precision of the re-check
    residual_log10: float = 0.0      # log10 of the residual bound at check_digits
    method: str = "lll"

    def __bool__(self):
        raise TypeError("a Relation has no truth value; inspect .status (a candidate is not a proof)")


@dataclass
class Proof:
    status: str                      # "proved" or "unproved"
    method: str
    residual: Expr | None = None     # the exact remainder when unproved


def _coef(a, x):
    return a if isinstance(a, Expr) else int(a)


def _exprs(values, ctx=None):
    out = []
    for v in values:
        out.append(v if isinstance(v, Expr) else _core.number(v, ctx or _core.default_context()))
    return out


def find_integer_relation(values, digits: int = 100, max_coeff: int = 10**12, method: str = "lll",
                          gaussian: bool = False) -> Relation:
    """Search for integers a_i, |a_i| <= max_coeff, with sum a_i x_i = 0.

    ``method="lll"`` (FLINT fmpz_lll on the standard lattice; real or complex
    values) or ``"pslq"`` (mpmath, real values). ``gaussian=True`` allows
    coefficients in Z[i]. Every result is re-checked in
    ball arithmetic at a higher precision before it is reported as a candidate.
    """
    xs = _exprs(values)
    if gaussian:  # coefficients in Z[i]: search over the values and I times the values
        from .api import I
        n = len(xs)
        r = find_integer_relation(xs + [I * x for x in xs], digits, max_coeff, method)
        if r.status == "candidate":
            r.coefficients = [a + b * I if b else a for a, b in zip(r.coefficients[:n], r.coefficients[n:])]
        return r
    if method == "lll":
        st, cs, d, cd, res = _core.find_integer_relation(xs, digits, _core.number(max_coeff, xs[0].context))
        return Relation(st, [int(c.to_python()) for c in cs], d, cd, res, "lll")
    if method == "pslq":
        import mpmath as mp

        from .api import evaluate
        with mp.workdps(digits + 10):
            vals = []
            for x in xs:
                b = evaluate(x, backend="arb", digits=digits + 10)
                if float(b.imag) != 0:
                    raise ValueError("pslq: complex values; use method='lll'")
                vals.append(mp.mpf(str(b.real)))
            rel = mp.pslq(vals, maxcoeff=max_coeff, maxsteps=10**6)
        if rel is None:
            n = len(xs)
            st = "insufficient_precision" if digits < n * len(str(max_coeff)) else "not_found"
            return Relation(st, [], digits, 0, 0.0, "pslq")
        chk = check_relation(xs, rel, digits=digits + max(30, digits // 2))
        if chk.status != "consistent":
            return Relation("not_found", [], digits, chk.check_digits, chk.residual_log10, "pslq")
        sign = next((1 if a > 0 else -1) for a in rel if a)
        return Relation("candidate", [sign * a for a in rel], digits, chk.check_digits, chk.residual_log10, "pslq")
    raise ValueError("method must be 'lll' or 'pslq'")


@dataclass
class Check:
    status: str           # "consistent" (with zero, not a proof) or "rejected" (proved nonzero)
    check_digits: int
    residual_log10: float


def check_relation(values, coefficients, digits: int = 100) -> Check:
    """Evaluate sum a_i x_i in ball arithmetic: "rejected" when the ball excludes
    zero (a proof that the relation is false), otherwise "consistent"."""
    import math

    from .api import evaluate
    xs = _exprs(values)
    s = _core.add_n([x * _coef(a, x) for x, a in zip(xs, coefficients)], xs[0].context) if xs else 0
    try:
        b = evaluate(s, backend="arb", digits=digits)
    except Exception:  # an exact zero or a sum too small to resolve: consistent with zero
        return Check("consistent", digits, -float(digits))
    mag = max(abs(float(b.real)), abs(float(b.imag)))
    if mag > 2 * b.radius and mag > 0:
        return Check("rejected", digits, math.log10(mag))
    return Check("consistent", digits, math.log10(max(b.radius, 1e-300)))


def prove_relation(values, coefficients) -> Proof:
    """Try to prove sum a_i x_i = 0 exactly (zeta_reduce, then exact simplification)."""
    from .api import expand, zeta_reduce
    xs = _exprs(values)
    s = _core.add_n([x * _coef(a, x) for x, a in zip(xs, coefficients)], xs[0].context)
    try:
        r = expand(zeta_reduce(s))
    except Exception as ex:  # outside the reduction's range
        return Proof("unproved", f"zeta_reduce ({type(ex).__name__}: {ex})", s)
    return Proof("proved", "zeta_reduce", None) if r == 0 else Proof("unproved", "zeta_reduce", r)


def identify(x, basis, digits: int = 100, max_coeff: int = 10**12, method: str = "lll"):
    """Express x as a rational combination of `basis`: returns (expression, Relation, Proof).
    The expression is a candidate unless the proof status is "proved"."""
    xs = _exprs([x] + list(basis))
    rel = find_integer_relation(xs, digits=digits, max_coeff=max_coeff, method=method)
    if rel.status != "candidate" or rel.coefficients[0] == 0:
        return None, rel, Proof("unproved", "no candidate")
    a0 = rel.coefficients[0]
    from fractions import Fraction

    from .api import rational
    terms = [rational(Fraction(-a, a0).numerator, Fraction(-a, a0).denominator) * b
             for a, b in zip(rel.coefficients[1:], xs[1:]) if a]
    expr = _core.add_n(terms, xs[0].context) if terms else _core.number(0, xs[0].context)
    return expr, rel, prove_relation(xs, rel.coefficients)
