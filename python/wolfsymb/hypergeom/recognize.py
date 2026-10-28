"""Recognition of hypergeometric structure (HG-11): sums, linear ODEs and integrals that produce or use the
heads hypergeometric0F1/1F1/U/2F1/PFQ (docs/plan-hypergeometric.md §4).

Sums (``hypergeometric_sum``, called by ``summation.closed_sum`` when the rational / geometric routes do not
apply):

- a hypergeometric term t(k) (t(k + 1)/t(k) rational in k: factorials, binomials, Pochhammer symbols, Gamma
  functions, powers c^k, rational factors) summed over k >= k0 is c * pFq(a; b; X) after normalising the
  start (``as_pfq``); classical closed forms are applied only when their preconditions are decided
  (``closed_pfq``: Chu-Vandermonde, Gauss, Kummer, Pfaff-Saalschütz, Dixon, Dougall's 5F4 and 7F6), then
  ``hyper_simplify``; otherwise the pFq head is the answer. Infinite sums are checked for convergence (p <= q,
  |X| < 1, or the decided parameter excess at |X| = 1), a terminating series is a finite sum;
- finite sums with a symbolic bound: Gosper's algorithm (indefinite hypergeometric summation), and for definite
  sums sum_k F(n, k) with natural boundaries Zeilberger's creative telescoping (a recurrence in n of order <= 2;
  a first-order recurrence gives the product closed form, a second-order one is searched for hypergeometric
  solutions by Petkovšek's Hyper); a partial sum of a convergent series without a closed form is the series minus
  its tail, t(N + 1) pFq(...);
- every closed form is checked: finite sums exactly at six values of the bound, infinite sums against mpmath's
  summation at sample values of the parameters.

ODEs (``ode_basis``, called by ``dsolve``): see the section "linear ODEs" below. Integrals
(``integrate_hypergeometric``, ``definite_route``): see the section "integrals".
"""

from __future__ import annotations

import contextvars
import itertools
from fractions import Fraction
from math import comb, factorial

from .. import api
from .._core import Expr
from ..errors import UnsupportedDomainError, WolfSymbError
from .system import E, T, as_fraction, depends, factor_list, free, integer_value, poly_coeffs, poly_degree

__all__ = ["term_ratio", "as_pfq", "closed_pfq", "hypergeometric_sum", "gosper", "zeilberger", "hyper_solutions",
           "ode_basis", "integrate_hypergeometric", "definite_route", "RULES"]


class NotHypergeometric(Exception):
    """The summand is not a hypergeometric term in the summation variable (or its ratio does not split)."""


RULES = {
    "chuVandermonde": "2F1(-m, b; c; 1) = (c - b)_m / (c)_m (m a nonnegative integer)",
    "gauss": "2F1(a, b; c; 1) = Gamma(c) Gamma(c-a-b) / (Gamma(c-a) Gamma(c-b)), Re(c - a - b) > 0",
    "kummer": "2F1(a, b; 1 + a - b; -1) = Gamma(1+a-b) Gamma(1+a/2) / (Gamma(1+a) Gamma(1+a/2-b)), Re(b) < 1",
    "saalschuetz": "3F2(-m, a, b; c, 1 + a + b - c - m; 1) = (c-a)_m (c-b)_m / ((c)_m (c-a-b)_m)",
    "dixon": "3F2(a, b, c; 1+a-b, 1+a-c; 1) = Gamma(1+a/2) Gamma(1+a-b) Gamma(1+a-c) Gamma(1+a/2-b-c) / "
             "(Gamma(1+a) Gamma(1+a/2-b) Gamma(1+a/2-c) Gamma(1+a-b-c)), Re(a/2 - b - c) > -1",
    "dougall5F4": "5F4(a, 1+a/2, b, c, d; a/2, 1+a-b, 1+a-c, 1+a-d; 1) = Gamma(1+a-b) Gamma(1+a-c) Gamma(1+a-d) "
                  "Gamma(1+a-b-c-d) / (Gamma(1+a) Gamma(1+a-b-c) Gamma(1+a-b-d) Gamma(1+a-c-d)), Re(b+c+d-a) < 1",
    "dougall7F6": "7F6(a, 1+a/2, b, c, d, e, -m; a/2, 1+a-b, 1+a-c, 1+a-d, 1+a-e, 1+a+m; 1) with 1 + 2a = b+c+d+e-m "
                  "= (1+a)_m (1+a-b-c)_m (1+a-b-d)_m (1+a-c-d)_m / ((1+a-b)_m (1+a-c)_m (1+a-d)_m (1+a-b-c-d)_m)",
}


# ============================================================================================== helpers

_FACT = "factorial"
_BINOM = "binomial"
_POCH = "pochhammer"


def _num(q) -> Expr:
    q = Fraction(q)
    return api.rational(q.numerator, q.denominator)


def _frac(e):
    return as_fraction(e)


def _is_inf(v) -> bool:
    return v is api.oo or (not isinstance(v, Expr) and str(v) == "oo") or (isinstance(v, Expr) and str(v) == "oo")


def _fresh(name, *exprs):
    used = set()
    for e in exprs:
        used |= {str(s) for s in free(e)}
    i = 0
    while f"{name}{i or ''}" in used:
        i += 1
    return api.symbol(f"{name}{i or ''}")


def _gamma(u):
    """Gamma(u) with exact values at positive integers and half-integers."""
    q = _frac(u)
    if q is not None:
        if q.denominator == 1:
            if q <= 0:
                raise ArithmeticError(f"Gamma({q}) is infinite")
            return api.number(factorial(int(q) - 1))
        if q.denominator == 2:
            from .special import _gamma as sg
            return sg(_num(q))
    return api.gamma(u)


def _rgamma_number(q: Fraction):
    """1/Gamma(q) for a rational q (0 at the poles)."""
    if q.denominator == 1 and q <= 0:
        return api.number(0)
    return 1 / _gamma(_num(q))


# -- facts: symbols known to be integers with a lower bound (the bound of a finite sum)

def _lin(e, facts):
    """(const, {symbol: coefficient}) when e is linear in the fact symbols with no other symbols, else None."""
    e = T(e)
    fs = free(e)
    if not fs <= set(facts):
        return None
    out = {}
    rest = e
    for s in fs:
        cs = poly_coeffs(rest, s)
        if not cs or max(cs) > 1 or min(cs) < 0:
            return None
        c1 = cs.get(1, api.number(0))
        if free(c1):
            return None
        out[s] = c1
        rest = T(rest - c1 * s)
    c0 = _frac(rest)
    if c0 is None:
        return None
    coefs = {}
    for s, c in out.items():
        q = _frac(c)
        if q is None:
            return None
        coefs[s] = q
    return c0, coefs


def _int_valued(e, facts) -> bool:
    r = _lin(e, facts)
    return r is not None and r[0].denominator == 1 and all(c.denominator == 1 for c in r[1].values())


def _min_value(e, facts):
    """The minimum of an integer-valued e over the facts' domains (None when unbounded below)."""
    r = _lin(e, facts)
    if r is None:
        return None
    c0, cs = r
    m = c0
    for s, c in cs.items():
        if c < 0:
            return None
        m += c * facts[s]
    return m


def _nonneg_int(e, facts) -> bool:
    """e is decided to be an integer >= 0 for every admissible value of the fact symbols."""
    if not _int_valued(e, facts):
        return False
    m = _min_value(e, facts)
    return m is not None and m >= 0


def _may_be_nonpos_int(e, facts) -> bool:
    """e may be a non-positive integer (a pole of Gamma): numbers decided, expressions in the fact symbols by
    their range; other symbolic expressions are generic (False)."""
    q = _frac(e)
    if q is not None:
        return q.denominator == 1 and q <= 0
    if not (free(e) & set(facts)):
        return False
    if not _int_valued(e, facts):
        return False if _lin(e, facts) is not None else True
    m = _min_value(e, facts)
    return m is None or m <= 0


# Assumptions on the parameters (closed_sum(..., assume=...)): {symbol: (lower bound, strict)} for real symbols.
# They decide convergence conditions and the preconditions of summation theorems (Gauss: Re(c - a - b) > 0), and
# are never used for integer-valuedness (facts).
ASSUME: contextvars.ContextVar = contextvars.ContextVar("wolfsymb_hypergeom_assume", default={})


def _assumed_positive(e, facts) -> bool:
    """e > 0 for every value allowed by the assumptions (and the facts): a linear form with nonnegative
    coefficients on bounded-below symbols whose minimum is positive (or zero with a strict bound used)."""
    bounds = dict(ASSUME.get())
    if not bounds:
        return False
    for P, strict in bounds.pop("forms", ()):          # e = c P with c > 0 for a form P > 0 (>= 0)
        q = _frac(T(e / P))
        if q is not None and q > 0 and strict:
            return True
    for s_, lo in facts.items():
        bounds.setdefault(s_, (Fraction(lo), False))
    lin = _lin(e, {s_: 0 for s_ in bounds})
    if lin is None:
        return False
    m, strict = lin[0], False
    for s_, c in lin[1].items():
        if c < 0:
            return False
        if c > 0:
            b, st = bounds[s_]
            m += c * b
            strict = strict or st
    return m > 0 or (m == 0 and strict)


def _positive_decided(e, facts) -> bool:
    """Re(e) > 0 decided: an exact number, or a linear form in the facts whose minimum is positive (or decided
    by the assumptions)."""
    r = api.re(e) if not free(e) else e
    q = _frac(r)
    if q is not None:
        return q > 0
    if _assumed_positive(e, facts):
        return True
    if not free(e) <= set(facts):
        return False
    lin = _lin(e, facts)
    if lin is None:
        return False
    m = lin[0]
    for s, c in lin[1].items():
        if c < 0:
            return False
        m += c * facts[s]
    return m > 0


# ============================================================================================== exact folding

def _fold_call(name, args):
    qs = [_frac(a) for a in args]
    if any(q is None for q in qs):
        return None
    if name == _FACT:
        q = qs[0]
        if q.denominator == 1:
            if q < 0:
                raise ArithmeticError(f"factorial({q}) is infinite")
            return api.number(factorial(int(q)))
        return _gamma(_num(q + 1))
    if name == "Gamma" and len(args) == 1:
        return _gamma(args[0])
    if name == _POCH:
        a, m = qs
        if m.denominator != 1:
            return _gamma(_num(a + m)) / _gamma(_num(a))
        out = Fraction(1)
        if m >= 0:
            for i in range(int(m)):
                out *= a + i
        else:
            for i in range(1, int(-m) + 1):
                out /= a - i
        return _num(out)
    if name == _BINOM:
        p, q = qs
        if q.denominator == 1:
            kk = int(q)
            if p.denominator == 1:
                pp = int(p)
                if pp >= 0:
                    return api.number(comb(pp, kk) if 0 <= kk else 0)
                if kk < 0:
                    if kk <= pp:
                        return api.number((-1) ** (pp - kk) * comb(-kk - 1, pp - kk))
                    return api.number(0)
                return api.number((-1) ** kk * comb(kk - pp - 1, kk))
            if kk < 0:
                return api.number(0)
            out = Fraction(1)
            for i in range(kk):
                out *= (p - i)
            return _num(out / factorial(kk))
        return _gamma(_num(p + 1)) * _rgamma_number(q + 1) * _rgamma_number(p - q + 1)
    return None


def fold(e):
    """e with factorial, binomial, pochhammer and Gamma at exact rational arguments evaluated (integers and
    half-integers exactly; pochhammer(a, m) with integer m expanded for symbolic a)."""
    e = E(e)
    memo = {}

    def go(n):
        if n in memo:
            return memo[n]
        m = n
        if n.args and n.kind in ("call", "add", "mul", "pow"):
            new = [go(a) for a in n.args]
            if any(p is not q and p != q for p, q in zip(new, n.args)):
                m = api.rebuild(n, new)
        if m.kind == "call" and m.name in (_FACT, _BINOM, _POCH, "Gamma") and not m.head.orders and not (m.name == "Gamma" and len(m.args) != 1):
            r = _fold_call(m.name, list(m.args))
            if r is None and m.name == _POCH:
                kk = integer_value(m.args[1])
                if kk is not None:
                    from .declare import poch
                    r = poch(m.args[0], kk)
            if r is None and m.name == _BINOM:
                dd = integer_value(T(m.args[0] - m.args[1]))
                if dd is not None and dd < 0:
                    r = api.number(0)                 # 1/Gamma(u - v + 1) = 0 (generic u)
            if r is None and m.name == _BINOM:
                kk = integer_value(m.args[1])
                if kk is not None:
                    if kk < 0:
                        r = api.number(0)
                    else:
                        r = api.number(1)
                        for i in range(kk):
                            r = r * (m.args[0] - i)
                        r = r / factorial(kk)
            if r is not None:
                m = r
        memo[n] = m
        return m

    return go(e)


def term_at(t, k, v):
    """t(k) at k = v, folded and simplified."""
    return T(fold(api.substitute(t, {k: v})))


# ============================================================================================== term ratio

def _rational_in(e, k) -> bool:
    if not depends(e, k):
        return True
    kd = e.kind
    if kd == "symbol":
        return True
    if kd in ("add", "mul"):
        return all(_rational_in(a, k) for a in e.args)
    if kd == "pow":
        return _rational_in(e.args[0], k) and integer_value(e.args[1]) is not None
    return False


def _shift_int(u, k):
    """d with u(k + 1) - u(k) = d an integer constant, else raise."""
    d = T(api.substitute(u, {k: k + 1}) - u)
    q = integer_value(d)
    if q is None:
        raise NotHypergeometric(f"the argument {api.to_text(u)} does not move by an integer when {k} -> {k} + 1")
    return q


def _gamma_ratio(u, k):
    """Gamma(u(k + 1))/Gamma(u(k)) as a rational function of k."""
    from .declare import poch
    return poch(u, _shift_int(u, k))


def _ratio(f, k):
    if not depends(f, k):
        return api.number(1)
    kd = f.kind
    if kd == "symbol":
        return (k + 1) / k
    if kd == "mul":
        out = api.number(1)
        for a in f.args:
            out = out * _ratio(a, k)
        return out
    if kd == "add":
        if not _rational_in(f, k):
            raise NotHypergeometric("a sum of terms that is not rational in the summation variable")
        return api.substitute(f, {k: k + 1}) / f
    if kd == "pow":
        base, ex = f.args
        if not depends(ex, k):
            n = integer_value(ex)
            r = _ratio(base, k)
            if n is not None:
                return r ** n
            r = T(r)
            if not depends(r, k):
                return r ** ex
            raise NotHypergeometric(f"a non-integer power of a non-constant ratio: {api.to_text(f)}")
        if depends(base, k):
            raise NotHypergeometric(f"a variable exponent on a variable base: {api.to_text(f)}")
        d = T(api.substitute(ex, {k: k + 1}) - ex)
        if depends(d, k):
            raise NotHypergeometric(f"the exponent of {api.to_text(f)} is not linear in {k}")
        return base ** d
    if kd == "call" and not f.head.orders:
        name, args = f.name, list(f.args)
        if name == "Gamma" and len(args) == 1:
            return _gamma_ratio(args[0], k)
        if name == _FACT:
            return _gamma_ratio(args[0] + 1, k)
        if name == _BINOM:
            u, v = args
            return _gamma_ratio(u + 1, k) / (_gamma_ratio(v + 1, k) * _gamma_ratio(u - v + 1, k))
        if name == _POCH:
            u, v = args
            return _gamma_ratio(u + v, k) / _gamma_ratio(u, k)
        if name == "exp":
            d = T(api.substitute(args[0], {k: k + 1}) - args[0])
            if depends(d, k):
                raise NotHypergeometric("exp of a non-linear argument")
            return api.exp(d)
    raise NotHypergeometric(f"{api.to_text(f)} is not a hypergeometric term in {k}")


def term_ratio(t, k):
    """t(k + 1)/t(k) as a rational function of k (raises NotHypergeometric when t is not a hypergeometric
    term: products of rational functions, c^k, exp(linear), Gamma, factorial, binomial and pochhammer of
    arguments that move by integers)."""
    r = T(_ratio(E(t), k))
    num, den = api.fraction(r)
    for p in (num, den):
        try:
            poly_degree(p, k)
            ok = all(not depends(c, k) for c in poly_coeffs(p, k).values())
        except (WolfSymbError, ValueError, TypeError):
            ok = False
        if not ok:
            raise NotHypergeometric(f"the term ratio {api.to_text(r)} is not rational in {k}")
    return r


def _linear_factors(poly, j):
    """(lead, [alpha]) with poly = lead * prod (j + alpha) (factors of degree 1 or 2 over the coefficient
    field; a quadratic gives two radical roots), else raise."""
    lead = api.number(1)
    roots = []
    for base, e in factor_list(poly):
        if not depends(base, j):
            lead = lead * base ** e
            continue
        cs = poly_coeffs(base, j)
        d = max(cs)
        if any(depends(c, j) for c in cs.values()):
            raise NotHypergeometric("coefficients depend on the variable")
        if d == 1:
            lead = lead * cs[1] ** e
            roots.extend([T(cs.get(0, api.number(0)) / cs[1])] * e)
        elif d == 2:
            a2, a1, a0 = cs[2], cs.get(1, api.number(0)), cs.get(0, api.number(0))
            disc = T(a1 ** 2 - 4 * a2 * a0)
            sq = api.sqrt(disc)
            lead = lead * a2 ** e
            roots.extend([T((a1 + sq) / (2 * a2)), T((a1 - sq) / (2 * a2))] * e)
        else:
            raise NotHypergeometric(f"the factor {api.to_text(base)} of the term ratio does not split into linear "
                                    "factors")
    return T(lead), roots


def as_pfq(t, k, k0, ratio=None, t0=None):
    """(t(k0), upper, lower, X) with sum_{j >= 0} t(k0 + j) = t(k0) pFq(upper; lower; X) (formally; the
    caller checks convergence; t0 overrides the value t(k0)). Raises NotHypergeometric."""
    r = term_ratio(t, k) if ratio is None else ratio
    j = _fresh("hgj", r, E(k0))
    rj = T(api.substitute(r, {k: k0 + j}))
    num, den = api.fraction(rj)
    ln, up = _linear_factors(num, j)
    ld, lo = _linear_factors(den, j)
    X = T(ln / ld)
    ones = [i for i, b in enumerate(lo) if b == 1]
    if ones:
        lo.pop(ones[0])
    else:
        up.append(api.number(1))
    # remove equal pairs (not non-positive integers: those truncate)
    from .special import _cancel
    up, lo = _cancel(up, lo)
    if t0 is None:
        t0 = term_at(t, k, k0)
    return t0, up, lo, X


def _terminating_degree(upper, facts):
    """The smallest decided m with an upper parameter -m (m a nonnegative integer), as an Expr, or None."""
    ms = [T(-a) for a in upper if _nonneg_int(T(-a), facts)]
    for m in ms:
        if all(_nonneg_int(T(o - m), facts) for o in ms):
            return m
    return ms[0] if ms else None


# ============================================================================================== closed forms

def _poch_gamma(x, m, facts):
    """(x)_m as Gamma functions (num args, den args, sign) choosing the representation without poles, or
    None: Gamma(x + m)/Gamma(x), or (-1)^m Gamma(1 - x)/Gamma(1 - x - m) when x may be a non-positive integer."""
    if not _may_be_nonpos_int(x, facts):
        if _may_be_nonpos_int(T(x + m), facts):
            return None
        return [T(x + m)], [x], api.number(1)
    y = T(1 - x)
    if _may_be_nonpos_int(y, facts):
        return None
    if _may_be_nonpos_int(T(y - m), facts):
        # (x)_m = 0 when x <= 0 < x + m ... decided only when -x is a nonnegative integer below m
        if _nonneg_int(T(-x), facts) and _nonneg_int(T(m + x - 1), facts):
            return [], [], api.number(0)
        return None
    return [y], [T(y - m)], api.number(-1) ** m


def _gammas(num, den, facts, sign=1):
    """sign * prod Gamma(num) / prod Gamma(den), or None when an argument may be a pole."""
    if any(_may_be_nonpos_int(a, facts) for a in num + den):
        return None
    out = E(sign)
    for a in num:
        out = out * _gamma(T(a))
    for a in den:
        out = out / _gamma(T(a))
    return out


def _poch_ratio(nums, dens, m, facts):
    """prod (x)_m over nums / prod (y)_m over dens, with Gamma functions for a symbolic m."""
    mi = integer_value(m)
    if mi is not None:
        from .declare import poch
        out = api.number(1)
        for x in nums:
            out = out * poch(x, mi)
        for y in dens:
            p = T(poch(y, mi))
            if p == 0:
                return None
            out = out / p
        return T(out)
    gn, gd, sign = [], [], api.number(1)
    for x in nums:
        r = _poch_gamma(x, m, facts)
        if r is None:
            return None
        if r[2] == 0:
            return api.number(0)
        gn += r[0]
        gd += r[1]
        sign = sign * r[2]
    for y in dens:
        r = _poch_gamma(y, m, facts)
        if r is None or r[2] == 0:
            return None
        gn += r[1]
        gd += r[0]
        sign = sign / r[2]
    return _gammas(gn, gd, facts, sign)


def _eq(a, b) -> bool:
    return T(a - b) == 0


def _match_lower(lower, targets):
    """True when the multiset lower equals targets (exact equality after together)."""
    if len(lower) != len(targets):
        return False
    rest = list(lower)
    for t in targets:
        for i, b in enumerate(rest):
            if _eq(b, t):
                del rest[i]
                break
        else:
            return False
    return True


def closed_pfq(upper, lower, X, facts=None):
    """(closed form, rule) for pFq(upper; lower; X) by a classical summation theorem whose preconditions are
    decided, or None. facts: {symbol: lower bound} for symbols known to be integers (bounds of finite sums)."""
    facts = facts or {}
    upper, lower = [T(a) for a in upper], [T(b) for b in lower]
    p, q = len(upper), len(lower)
    one, minus = _eq(X, 1), _eq(X, -1)
    m = _terminating_degree(upper, facts)
    if p == 2 and q == 1 and one:
        c = lower[0]
        for i in (0, 1):
            a, b = upper[i], upper[1 - i]
            if m is not None and _eq(-a, m):
                r = _poch_ratio([T(c - b)], [c], m, facts)
                if r is not None:
                    return r, "chuVandermonde"
        a, b = upper
        if m is None and _positive_decided(T(c - a - b), facts):
            r = _gammas([c, T(c - a - b)], [T(c - a), T(c - b)], facts)
            if r is not None:
                return r, "gauss"
    if p == 2 and q == 1 and minus:
        c = lower[0]
        for i in (0, 1):
            a, b = upper[i], upper[1 - i]
            if _eq(c, 1 + a - b) and (m is not None or _positive_decided(T(1 - b), facts)):
                r = _gammas([T(1 + a - b), T(1 + a / 2)], [T(1 + a), T(1 + a / 2 - b)], facts)
                if r is not None:
                    return r, "kummer"
    if p == 3 and q == 2 and one and m is not None:
        for i in range(3):
            if not _eq(-upper[i], m):
                continue
            a, b = [upper[j] for j in range(3) if j != i]
            for c, d in ((lower[0], lower[1]), (lower[1], lower[0])):
                if _eq(d, 1 + a + b - c - m):
                    r = _poch_ratio([T(c - a), T(c - b)], [c, T(c - a - b)], m, facts)
                    if r is not None:
                        return r, "saalschuetz"
    if p == 3 and q == 2 and one:
        for i in range(3):
            a = upper[i]
            b, c = [upper[j] for j in range(3) if j != i]
            if not _match_lower(lower, [1 + a - b, 1 + a - c]):
                continue
            if not (m is not None or _positive_decided(T(1 + a / 2 - b - c), facts)):
                continue
            r = _gammas([T(1 + a / 2), T(1 + a - b), T(1 + a - c), T(1 + a / 2 - b - c)],
                        [T(1 + a), T(1 + a / 2 - b), T(1 + a / 2 - c), T(1 + a - b - c)], facts)
            if r is not None:
                return r, "dixon"
    if p == 5 and q == 4 and one:
        for i in range(5):
            a = upper[i]
            js = [j for j in range(5) if j != i and _eq(upper[j], 1 + a / 2)]
            if not js or not any(_eq(bb, a / 2) for bb in lower):
                continue
            rest = [upper[j] for j in range(5) if j not in (i, js[0])]
            low = list(lower)
            low.pop(next(t for t, bb in enumerate(low) if _eq(bb, a / 2)))
            b, c, d = rest
            if not _match_lower(low, [1 + a - b, 1 + a - c, 1 + a - d]):
                continue
            if not (m is not None or _positive_decided(T(1 + a - b - c - d), facts)):
                continue
            r = _gammas([T(1 + a - b), T(1 + a - c), T(1 + a - d), T(1 + a - b - c - d)],
                        [T(1 + a), T(1 + a - b - c), T(1 + a - b - d), T(1 + a - c - d)], facts)
            if r is not None:
                return r, "dougall5F4"
    if p == 7 and q == 6 and one and m is not None:
        r = _dougall7(upper, lower, m, facts)
        if r is not None:
            return r, "dougall7F6"
    return None


def _dougall7(upper, lower, m, facts):
    for i in range(7):
        a = upper[i]
        js = [j for j in range(7) if j != i and _eq(upper[j], 1 + a / 2)]
        if not js or not any(_eq(bb, a / 2) for bb in lower):
            continue
        rest = [upper[j] for j in range(7) if j not in (i, js[0])]
        tl = [t for t, x in enumerate(rest) if _eq(x, -m)]
        if not tl:
            continue
        rest.pop(tl[0])
        low = list(lower)
        low.pop(next(t for t, bb in enumerate(low) if _eq(bb, a / 2)))
        b, c, d, e = rest
        if not _match_lower(low, [1 + a - b, 1 + a - c, 1 + a - d, 1 + a - e, 1 + a + m]):
            continue
        for bb, cc, dd, ee in itertools.permutations([b, c, d, e]):
            if _eq(1 + 2 * a, bb + cc + dd + ee - m):
                return _poch_ratio([T(1 + a), T(1 + a - bb - cc), T(1 + a - bb - dd), T(1 + a - cc - dd)],
                                   [T(1 + a - bb), T(1 + a - cc), T(1 + a - dd), T(1 + a - bb - cc - dd)], m, facts)
    return None


# ============================================================================================== presentation

def _mul_parts(e):
    """[(base, integer exponent)] of a product (non-integer powers stay whole bases)."""
    out = []
    for f in (e.args if e.kind == "mul" else [e]):
        if f.kind == "pow":
            ex = integer_value(f.args[1])
            if ex is not None:
                out.append((f.args[0], ex))
                continue
        out.append((f, 1))
    return out


def _gamma_normal(e, facts):
    """A product of Gamma functions and other factors in a normal form: Gamma (and factorial) factors whose
    arguments differ by integers merged, complete sets Gamma(z + j/m), j = 1..m-1, by Gauss's multiplication
    formula, Gamma(q) Gamma(1 - q) of numbers by reflection, and linear factors absorbed (x Gamma(x) =
    Gamma(x + 1), Gamma(x)/(x - 1) = Gamma(x - 1))."""
    from ..summation import _split_constant
    from ..definite import rewrite

    def to_gamma(n):
        if n.kind == "call" and n.name == _FACT and not n.head.orders:
            return api.gamma(n.args[0] + 1)
        return n

    e = T(rewrite(E(e), to_gamma))
    if e.kind == "add":
        return e
    num, den = api.fraction(e)
    gam = {}                      # Gamma argument -> exponent
    other = []                    # (base, exponent)
    for part, sg in ((num, 1), (den, -1)):
        for base, ex in _mul_parts(part):
            if base.kind == "call" and base.name == "Gamma" and not base.head.orders and len(base.args) == 1:
                u = T(base.args[0])
                gam[u] = gam.get(u, 0) + sg * ex
            elif base.kind == "add" and free(base):
                for b2, e2 in factor_list(base):
                    other.append((b2, sg * ex * e2))
            else:
                other.append((base, sg * ex))

    def add_gamma(u, ex):
        u = T(u)
        gam[u] = gam.get(u, 0) + ex

    def classes():
        groups = {}
        for u, ex in gam.items():
            if ex == 0:
                continue
            sp, q = _split_constant(u)
            groups.setdefault(str(sp), (sp, {}))[1].setdefault(q - (q.numerator // q.denominator), []).append((q, ex))
        return groups

    # merge each class into one Gamma at the lowest argument
    def merge():
        for key, (sp, cls) in classes().items():
            for fr, items in cls.items():
                if len(items) < 2:
                    continue
                q0 = min(q for q, _ in items)
                x0 = T(sp + _num(q0))
                tot = 0
                for q, ex in items:
                    tot += ex
                    gam[T(sp + _num(q))] = 0
                    for i in range(int(q - q0)):
                        other.append((T(x0 + i), ex))
                gam[x0] = gam.get(x0, 0) + tot

    merge()
    # reflection of numbers, multiplication formula for symbolic integer-valued parts
    for key, (sp, cls) in list(classes().items()):
        if not free(sp):
            for fr, items in cls.items():
                (q, ex), = items[:1]
                if len(items) == 1 and Fraction(0) < fr < Fraction(1, 2):
                    partner = [(q2, e2) for q2, e2 in cls.get(1 - fr, []) if e2 == ex]
                    if partner and q.denominator > 1:
                        # Gamma(q) Gamma(q2) with q = fr + i, q2 = 1 - fr + j: shift both to fr and 1 - fr
                        q2 = partner[0][0]
                        for x_, target in ((q, fr), (q2, 1 - fr)):
                            gam[_num(x_)] = gam.get(_num(x_), 0) - ex
                            d = int(x_ - target)
                            for i in range(d):
                                other.append((_num(target + i), ex))
                        other.append((api.pi / api.sin(api.pi * _num(fr)), ex))
            continue
        if not _int_valued(sp, facts):
            continue
        fracs = [fr for fr in cls if fr != 0]
        if not fracs:
            continue
        m = 1
        for fr in fracs:
            m = m * fr.denominator // __import__("math").gcd(m, fr.denominator)
        need = [Fraction(j, m) for j in range(1, m)]
        if m < 2 or set(need) != set(fracs):
            continue
        exps = {fr: sum(ex for _, ex in cls[fr]) for fr in need}
        E_ = exps[need[0]]
        if any(v != E_ for v in exps.values()) or any(len(cls[fr]) != 1 for fr in need):
            continue
        msp = _min_value(sp, facts)
        if msp is None:
            continue
        N = 0
        while m * (msp + N) < 1:
            N += 1
        z = T(sp + N)
        for fr in need:
            (q, ex), = cls[fr]
            x_ = T(sp + _num(q))
            target = T(z + _num(fr))
            gam[x_] = gam.get(x_, 0) - ex
            d = int(q - (N + fr))                     # x_ = target + d
            if d > 0:
                for i in range(d):
                    other.append((T(target + i), ex))
            else:
                for i in range(-d):
                    other.append((T(x_ + i), -ex))
        # prod_{j=1}^{m-1} Gamma(z + j/m) = (2 pi)^((m-1)/2) m^(1/2 - m z) Gamma(m z)/Gamma(z)
        other.append(((2 * api.pi) ** api.rational(m - 1, 2) * api.number(m) ** (api.rational(1, 2) - m * z), E_))
        add_gamma(m * z, E_)
        add_gamma(z, -E_)
    merge()
    # absorb linear factors into Gamma functions
    changed = True
    while changed:
        changed = False
        for u in list(gam):
            ex = gam[u]
            if ex not in (1, -1):
                continue
            for idx, (base, be) in enumerate(other):
                if be == 0 or not free(base) or base.kind not in ("add", "symbol"):
                    continue
                for shift, sign_needed in ((0, ex), (-1, -ex)):
                    target = T(u + shift)
                    ratio = T(base / target)
                    if free(ratio) or ratio == 0:
                        continue
                    if (be > 0) != (sign_needed > 0):
                        continue
                    newu = T(u + 1) if shift == 0 else T(u - 1)
                    if shift == -1 and _int_valued(newu, facts):
                        mv = _min_value(newu, facts)
                        if mv is None or mv < 1:
                            continue
                    gam[u] = 0
                    add_gamma(newu, ex)
                    other[idx] = (base, be - (1 if be > 0 else -1))
                    other.append((ratio, 1 if be > 0 else -1))
                    changed = True
                    break
                if changed:
                    break
            if changed:
                break
    out = _powers_normal(other)
    for u, ex in gam.items():
        if ex:
            out = out * api.gamma(u) ** ex
    return out


def _small_factor(n: int):
    """{prime: exponent} of a positive integer by trial division (None when a cofactor > 10^6 remains)."""
    out = {}
    d = 2
    while d * d <= n and d < 10 ** 6:
        while n % d == 0:
            out[d] = out.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        if n > 10 ** 12:
            return None
        out[n] = out.get(n, 0) + 1
    return out


def _powers_normal(items):
    """The product of base^exponent items with rational numbers and powers c^u of rational c collected per
    prime ((-27)^n 3^(-3 n) = (-1)^n)."""
    primes, sign = {}, api.number(0)
    out = api.number(1)
    for base, be in items:
        if not be:
            continue
        c, u = None, None
        q = _frac(base)
        if q is not None:
            c, u = q, api.number(1)
        elif base.kind == "pow" and _frac(base.args[0]) is not None:
            c, u = _frac(base.args[0]), base.args[1]
        if c is None or c == 0:
            out = out * base ** be
            continue
        fn, fd = _small_factor(abs(c.numerator)), _small_factor(c.denominator)
        if fn is None or fd is None:
            out = out * base ** be
            continue
        if c < 0:
            sign = sign + u * be
        for pr, ee in fn.items():
            primes[pr] = primes.get(pr, api.number(0)) + u * be * ee
        for pr, ee in fd.items():
            primes[pr] = primes.get(pr, api.number(0)) - u * be * ee
    sg = T(sign)
    sv = integer_value(sg)
    if sv is not None:
        if sv % 2:
            out = -out
    else:
        out = out * api.number(-1) ** sg
    for pr, ee in sorted(primes.items()):
        ee = T(ee)
        if ee != 0:
            out = out * api.number(pr) ** ee
    return out


def pretty(e, facts=None):
    """Gamma functions in a normal form (_gamma_normal), then those of integer-valued arguments (in the fact
    symbols) as factorials and Gamma(s + 1/2) with s >= 0 integer-valued by the duplication formula; numbers
    exactly."""
    facts = facts or {}
    e = E(e)
    if e.kind == "add":
        return api.add(*[pretty(t, facts) for t in e.args])
    try:
        e = _gamma_normal(e, facts)
    except (WolfSymbError, ArithmeticError, ValueError, TypeError):
        pass

    def fn(n):
        if n.kind == "pow" and n.args[0] == 0 and free(n.args[1]):
            mv = _min_value(n.args[1], facts) if _lin(n.args[1], facts) is not None else None
            if mv is not None and mv > 0:
                return api.number(0)
        if n.kind == "call" and n.name == "Gamma" and not n.head.orders and len(n.args) == 1:
            u = n.args[0]
            q = _frac(u)
            if q is not None:
                try:
                    return _gamma(u)
                except ArithmeticError:
                    return n
            if not free(u):
                return n
            if _int_valued(u, facts):
                mv = _min_value(u, facts)
                if mv is not None and mv >= 1:
                    return api.function(_FACT, 1)(T(u - 1))
            v = T(u - api.rational(1, 2))
            if _int_valued(v, facts):
                mv = _min_value(v, facts)
                if mv is not None and mv >= 0:
                    fct = api.function(_FACT, 1)
                    return api.sqrt(api.pi) * fct(T(2 * v)) / (api.number(4) ** v * fct(v))
        return n

    from ..definite import rewrite
    return rewrite(e, fn)


# ============================================================================================== numerics

def _mp_value(e, env):
    """mpmath value of an expression with factorial/binomial/pochhammer/Gamma heads (env: symbol -> mp)."""
    from .system import mp_eval

    def fn(n):
        if n.kind == "call" and not n.head.orders:
            if n.name == _FACT:
                return api.gamma(n.args[0] + 1)
            if n.name == _BINOM:
                u, v = n.args
                return api.gamma(u + 1) / (api.gamma(v + 1) * api.gamma(u - v + 1))
            if n.name == _POCH:
                u, v = n.args
                return api.gamma(u + v) / api.gamma(u)
        return n

    from ..definite import rewrite
    return mp_eval(rewrite(E(e), fn), env)


def _sample_params(exprs, avoid):
    picks = [Fraction(3, 7), Fraction(5, 11), Fraction(2, 9), Fraction(7, 13), Fraction(4, 17), Fraction(6, 19)]
    syms = set()
    for e in exprs:
        syms |= free(e)
    syms -= set(avoid)
    return {s: _num(picks[i % len(picks)]) for i, s in enumerate(sorted(syms, key=str))}


def _numeric_series(f, k, a, params, dps=30):
    """sum_{k >= a} f numerically (mpmath nsum) at the parameter values."""
    import mpmath as mp
    g = api.substitute(f, params) if params else f
    a0 = integer_value(api.substitute(E(a), params) if params else E(a))
    if a0 is None:
        raise ValueError("start")
    with mp.workdps(dps + 10):
        def term(kk):
            return _mp_value(g, {str(k): mp.mpf(int(kk))})
        v = mp.nsum(term, [a0, mp.inf])
    return complex(v)


def _check_recognition(f, k, a, t0, up, lo, X, N=10):
    """The first N terms of t0 pFq(up; lo; X) equal f(a + j) (exactly, parameters at sample values)."""
    params = _sample_params([f, E(a), t0, X] + list(up) + list(lo), [k])
    sub = (lambda e: api.substitute(E(e), params)) if params else E
    fv, c = sub(f), sub(t0)
    ups, los, Xv = [sub(u) for u in up], [sub(b) for b in lo], sub(X)
    av = sub(a)
    try:
        for j in range(N):
            if T(fold(api.substitute(fv, {k: T(av + j)})) - c) != 0:
                return False
            nxt = api.number(1)
            for u in ups:
                nxt = nxt * (u + j)
            for b in los:
                nxt = nxt / (b + j)
            c = T(c * nxt * Xv / (j + 1))
    except (ArithmeticError, WolfSymbError, ZeroDivisionError):
        return None
    return True


def _check_closed(value, up, lo, X):
    """value == pFq(up; lo; X) numerically (mpmath; parameters at sample values); None when not checkable."""
    import mpmath as mp
    params = _sample_params([value, X] + list(up) + list(lo), [])
    sub = (lambda e: api.substitute(E(e), params)) if params else E
    try:
        with mp.workdps(30):
            from .system import to_mp
            ref = mp.hyper([to_mp(sub(u)) for u in up], [to_mp(sub(b)) for b in lo], to_mp(sub(X)))
            got = complex(api.evaluate(sub(value), backend="arb", digits=25))
    except Exception:  # noqa: BLE001
        return None
    ref = complex(ref)
    return abs(ref - got) <= 1e-15 * max(1.0, abs(ref))


def _check_infinite(value, f, k, a):
    """value == sum_{k >= a} f numerically (parameters at sample values); False when the check fails, None
    when it cannot be made."""
    params = _sample_params([f, E(a), value], [k])
    try:
        num = _numeric_series(f, k, a, params)
        got = complex(api.evaluate(api.substitute(value, params) if params else value, backend="arb", digits=25))
    except Exception:  # noqa: BLE001 - nsum or the evaluation failed: no check possible
        return None
    return abs(num - got) <= 1e-12 * max(1.0, abs(num))


def _check_finite(value, f, k, a, b, bsym, lo, count=6):
    """value == sum_{k = a}^{b} f exactly for bsym = lo .. lo + count - 1 (other parameters at rational sample
    values when there are any)."""
    params = _sample_params([f, E(a), E(b), value], [k, bsym])
    fv = api.substitute(f, params) if params else f
    vv = api.substitute(value, params) if params else value
    av = api.substitute(E(a), params) if params else E(a)
    bv = api.substitute(E(b), params) if params else E(b)
    for nv in range(lo, lo + count):
        A = integer_value(T(api.substitute(av, {bsym: nv})))
        B = integer_value(T(api.substitute(bv, {bsym: nv})))
        if A is None or B is None:
            return False
        s = api.number(0)
        try:
            fn = api.substitute(fv, {bsym: nv})
            for kk in range(A, B + 1):
                s = s + term_at(fn, k, kk)
            want = T(s)
            got = T(fold(api.substitute(vv, {bsym: nv})))
        except (ArithmeticError, WolfSymbError, ZeroDivisionError):
            return False
        if T(want - got) != 0:
            try:
                d = complex(api.evaluate(want - got, backend="arb", digits=30))
            except Exception:  # noqa: BLE001
                return False
            if abs(d) > 1e-20 * max(1.0, abs(complex(api.evaluate(want, backend="arb", digits=30)))):
                return False
    return True


# ============================================================================================== Gosper

def _poly_factors(p, k):
    """(constant, {monic factor in k: multiplicity}) of a polynomial in k."""
    const = api.number(1)
    out = {}
    for base, e in factor_list(p):
        if not depends(base, k):
            const = const * base ** e
            continue
        cs = poly_coeffs(base, k)
        lc = cs[max(cs)]
        const = const * lc ** e
        mb = T(base / lc)
        out[mb] = out.get(mb, 0) + e
    return T(const), out


def _dispersion(p, q, k):
    """h >= 0 (int) with p(k) = q(k + h) for monic irreducible p, q of the same degree, else None."""
    cp, cq = poly_coeffs(p, k), poly_coeffs(q, k)
    d = max(cp)
    if max(cq) != d:
        return None
    if d == 0:
        return None
    h = T((cp.get(d - 1, api.number(0)) - cq.get(d - 1, api.number(0))) / d)
    hv = integer_value(h)
    if hv is None or hv < 0:
        return None
    if T(api.expand(api.substitute(q, {k: k + hv}) - p)) != 0:
        return None
    return hv


def _gp_form(r, k):
    """Gosper-Petkovšek form r = a(k)/b(k) * c(k + 1)/c(k), gcd(a(k), b(k + h)) = 1 for h >= 0:
    (a, b, c) polynomials (the constant goes into a)."""
    num, den = api.fraction(T(r))
    ca, A = _poly_factors(num, k)
    cb, B = _poly_factors(den, k)
    c = api.number(1)
    changed = True
    while changed:
        changed = False
        for pa in list(A):
            for pb in list(B):
                if A.get(pa, 0) == 0 or B.get(pb, 0) == 0:
                    continue
                h = _dispersion(pa, pb, k)
                if h is None:
                    continue
                # pa(k) = pb(k + h): remove pa from a, pb from b, c *= prod_{i=1}^{h} pa(k - i)
                A[pa] -= 1
                B[pb] -= 1
                for i in range(1, h + 1):
                    c = c * api.substitute(pa, {k: k - i})
                changed = True
    a = T(ca / cb)
    for f, e in A.items():
        if e:
            a = a * f ** e
    b = api.number(1)
    for f, e in B.items():
        if e:
            b = b * f ** e
    return api.expand(a), api.expand(b), api.expand(c)


def _gosper_poly(a, b, c, k, extra=(), max_degree=40):
    """A polynomial x(k) with a(k) x(k + 1) - b(k - 1) x(k) = c(k) (c may be linear in the unknowns
    ``extra``): (x, {extra: value}) or None."""
    from ..algebra import solve_linear
    bm = api.expand(api.substitute(b, {k: k - 1}))
    da, db = poly_degree(a, k), poly_degree(bm, k)
    dc = poly_degree(c, k)
    ca, cb = poly_coeffs(a, k), poly_coeffs(bm, k)
    cands = []
    if da != db or T(ca[da] - cb[db]) != 0:
        cands.append(dc - max(da, db))
    else:
        l = da
        cands.append(dc - l + 1)
        d0 = T((cb.get(l - 1, api.number(0)) - ca.get(l - 1, api.number(0))) / ca[l])
        dv = integer_value(d0)
        if dv is not None:
            cands.append(dv)
    d = max(cands)
    if d < 0 or d > max_degree:
        if d < 0 and not extra:
            return None
        if d > max_degree:
            return None
        d = max(d, 0)
    xs = [api.symbol(f"hgx{i}") for i in range(d + 1)]
    X = sum((xi * k ** i for i, xi in enumerate(xs)), api.number(0))
    res = api.expand(a * api.substitute(X, {k: k + 1}) - bm * X - c)
    eqs = [v for v in poly_coeffs(res, k).values() if v != 0]
    unknowns = xs + list(extra)
    try:
        sol = solve_linear(eqs, unknowns)
    except (WolfSymbError, ZeroDivisionError):
        return None
    if not sol.consistent:
        return None
    zero = {u: api.number(0) for u in sol.free}
    vals = {u: T(api.substitute(sol.get(u, u), zero)) for u in unknowns}
    x = T(api.substitute(X, vals))
    return x, {u: vals[u] for u in extra}


def gosper(t, k, ratio=None):
    """Gosper's algorithm: a rational R(k) with z(k) = R(k) t(k) satisfying z(k + 1) - z(k) = t(k), or None
    when t has no hypergeometric antidifference."""
    r = term_ratio(t, k) if ratio is None else ratio
    a, b, c = _gp_form(r, k)
    sol = _gosper_poly(a, b, c, k)
    if sol is None:
        return None
    x = sol[0]
    if x == 0:
        return None
    R = T(api.substitute(b, {k: k - 1}) * x / c)
    return R


# ============================================================================================== Zeilberger

def _n_ratio(F, n):
    return term_ratio(F, n)


def _lcm(polys, k):
    fac = {}
    const = api.number(1)
    for p in polys:
        _, fs = _poly_factors(p, k)
        for f, e in fs.items():
            fac[f] = max(fac.get(f, 0), e)
    out = const
    for f, e in fac.items():
        out = out * f ** e
    return api.expand(out)


def zeilberger(F, n, k, max_order=2, budget=None):
    """Creative telescoping (Zeilberger): ([s_0(n), ..., s_J(n)], R(n, k)) with
    sum_j s_j(n) F(n + j, k) = G(n, k + 1) - G(n, k), G = R F, for the smallest order J <= max_order, or None.
    budget (seconds): orders >= 3 are not tried once the lower orders have used a third of it."""
    import time as _time
    t0 = _time.perf_counter()
    rn = _n_ratio(F, n)
    rk = term_ratio(F, k)
    for J in range(1, max_order + 1):
        if J >= 3 and budget is not None and _time.perf_counter() - t0 > budget / 3:
            break
        rs = [api.number(1)]
        for j in range(1, J + 1):
            rs.append(T(rs[-1] * api.substitute(rn, {n: n + j - 1})))
        nums, dens = zip(*[api.fraction(x) for x in rs])
        D = _lcm(dens, k)
        Ps = [api.expand(T(nums[j] * D / dens[j])) for j in range(J + 1)]
        sig = [api.symbol(f"hgs{j}") for j in range(J)]
        p0 = api.expand(sum((s * P for s, P in zip(sig, Ps[:J])), api.number(0)) + Ps[J])
        rbar = T(rk * D / api.substitute(D, {k: k + 1}))
        a, b, c = _gp_form(rbar, k)
        sol = _gosper_poly(a, b, api.expand(c * p0), k, extra=sig)
        if sol is None:
            continue
        x, vals = sol
        coeffs = [vals[s] for s in sig] + [api.number(1)]
        if all(T(cf) == 0 for cf in coeffs[:J]) and x == 0:
            continue
        # G = R F with R = b(k - 1) x(k) / (c(k) D(k)) ... times the p0 normalisation of t-bar
        R = T(api.substitute(b, {k: k - 1}) * x / (c * D)) if x != 0 else api.number(0)
        return coeffs, R
    return None


# ============================================================================================== Hyper (order 2)

def _monic_divisors(p, n):
    const, fs = _poly_factors(p, n)
    items = []
    for f, e in fs.items():
        items.extend([f] * e)
    seen = set()
    out = []
    for r in range(len(items) + 1):
        for comb_ in itertools.combinations(range(len(items)), r):
            d = api.number(1)
            for i in comb_:
                d = d * items[i]
            d = api.expand(d)
            key = str(d)
            if key not in seen:
                seen.add(key)
                out.append(d)
    return out


def hyper_solutions(coeffs, n, max_divisors=64):
    """Petkovšek's Hyper for sum_j coeffs[j](n) y(n + j) = 0 (polynomial coefficients): the list of rational
    functions rho(n) = y(n + 1)/y(n) of hypergeometric solutions found."""
    J = len(coeffs) - 1
    cs = [api.expand(c) for c in coeffs]
    if J == 1:
        return [T(-cs[0] / cs[1])]
    As = _monic_divisors(cs[0], n)
    Bs = _monic_divisors(api.substitute(cs[J], {n: n - J + 1}), n)
    if len(As) * len(Bs) > max_divisors ** 2:
        return []
    out = []
    Z = api.symbol("hgZ")
    for A in As:
        for B in Bs:
            # P_j(n) = cs[j] prod_{i<j} A(n+i) prod_{i=j}^{J-1} B(n+i)
            Ps = []
            for j in range(J + 1):
                P = cs[j]
                for i in range(j):
                    P = P * api.substitute(A, {n: n + i})
                for i in range(j, J):
                    P = P * api.substitute(B, {n: n + i})
                Ps.append(api.expand(P))
            degs = [poly_degree(P, n) for P in Ps]
            dmax = max(degs)
            eqZ = sum((poly_coeffs(P, n).get(dmax, api.number(0)) * Z ** j for j, P in enumerate(Ps)
                       if poly_degree(P, n) == dmax), api.number(0))
            try:
                from ..calculus import _solve_for
                zs = [z for z in _solve_for(eqZ, Z) if T(z) != 0]
            except (WolfSymbError, ValueError):
                continue
            for z in zs:
                # sum_j z^j P_j(n) C(n + j) = 0 for a polynomial C
                C = _poly_solution([T(z ** j * P) for j, P in enumerate(Ps)], n)
                if C is None or C == 0:
                    continue
                rho = T(z * A / B * api.substitute(C, {n: n + 1}) / C)
                if all(T(rho - o) != 0 for o in out):
                    out.append(rho)
    return out


def _poly_solution(Ps, n, max_degree=30):
    """A nonzero polynomial C with sum_j Ps[j](n) C(n + j) = 0 (degree by the standard bound), or None."""
    from ..algebra import solve_linear
    J = len(Ps) - 1
    # degree bound from the two leading orders: sum_j P_j(n) C(n + j) with deg C = d has the coefficient of
    # n^(D + d) sum_j c_(j,D), and of n^(D + d - 1) sum_j c_(j,D-1) + d sum_j j c_(j,D)
    degrees = range(0, max_degree + 1)
    try:
        D = max(poly_degree(P, n) for P in Ps)
        lead = [poly_coeffs(P, n) for P in Ps]
        s0 = T(sum((c.get(D, api.number(0)) for c in lead), api.number(0)))
        s1 = T(sum((j * c.get(D, api.number(0)) for j, c in enumerate(lead)), api.number(0)))
        t0 = T(sum((c.get(D - 1, api.number(0)) for c in lead), api.number(0)))
        if s0 != 0 and not free(s0):
            return None
        if s0 == 0 and s1 != 0 and not free(s1) and not free(t0):
            dv = integer_value(T(-t0 / s1))
            if dv is None or dv < 0 or dv > max_degree:
                return None
            degrees = [dv]
    except (WolfSymbError, ArithmeticError, ZeroDivisionError, ValueError, TypeError):
        pass
    for d in degrees:
        cs = [api.symbol(f"hgc{i}") for i in range(d + 1)]
        C = sum((c * n ** i for i, c in enumerate(cs)), api.number(0))
        res = api.expand(sum((P * api.substitute(C, {n: n + j}) for j, P in enumerate(Ps)), api.number(0)))
        eqs = [v for v in poly_coeffs(res, n).values() if v != 0]
        eqs.append(cs[-1] - 1)
        try:
            sol = solve_linear(eqs, cs)
        except (WolfSymbError, ZeroDivisionError):
            continue
        if sol.consistent:
            zero = {u: api.number(0) for u in sol.free}
            return T(api.substitute(api.substitute(C, dict(sol)), zero))
        if d >= 8 and J >= 2:
            break
    return None


# ============================================================================================== similar terms

def _gamma_split(t, k):
    """(rational part, {Gamma argument: exponent}, {base: exponent}) with t = rational * prod Gamma(u)^e *
    prod base^(exponent) (exponents of the bases linear in k), or None when t has another factor."""
    rat, gam, pows = api.number(1), {}, {}

    def add_gamma(u, e):
        u = T(u)
        gam[u] = gam.get(u, 0) + e

    def walk(f, e):
        if not depends(f, k) or (_rational_in(f, k) and f.kind != "pow"):
            return ("rat", f ** e)
        kd = f.kind
        if kd == "mul":
            out = api.number(1)
            for a in f.args:
                r = walk(a, e)
                if r is None:
                    return None
                out = out * r[1]
            return ("rat", out)
        if kd == "pow":
            base, ex = f.args
            n = integer_value(ex)
            if n is not None:
                return walk(base, e * n)
            if not depends(base, k) and depends(ex, k):
                pows[base] = T(pows.get(base, api.number(0)) + e * ex)
                return ("rat", api.number(1))
            if _rational_in(base, k) and not depends(ex, k):
                return None
            return None
        if kd == "call" and not f.head.orders:
            name, args = f.name, list(f.args)
            if name == "Gamma" and len(args) == 1:
                add_gamma(args[0], e)
            elif name == _FACT:
                add_gamma(args[0] + 1, e)
            elif name == _BINOM:
                u, v = args
                add_gamma(u + 1, e)
                add_gamma(v + 1, -e)
                add_gamma(u - v + 1, -e)
            elif name == _POCH:
                u, v = args
                add_gamma(u + v, e)
                add_gamma(u, -e)
            elif name == "exp":
                pows[api.exp(api.number(1))] = T(pows.get(api.exp(api.number(1)), api.number(0)) + e * args[0])
            else:
                return None
            return ("rat", api.number(1))
        if _rational_in(f, k):
            return ("rat", f ** e)
        return None

    r = walk(E(t), 1)
    if r is None:
        return None
    rat = r[1]
    return rat, {u: e for u, e in gam.items() if e}, {b: x for b, x in pows.items() if T(x) != 0}


def similar_quotient(t, t1, k):
    """The rational function q(k) with t = q t1 when t / t1 is rational in k (Gamma functions whose arguments
    differ by integers cancel to Pochhammer symbols), else None."""
    from .declare import poch
    s, s1 = _gamma_split(t, k), _gamma_split(t1, k)
    if s is None or s1 is None:
        return None
    rat = T(s[0] / s1[0])
    gam = dict(s[1])
    for u, e in s1[1].items():
        gam[u] = gam.get(u, 0) - e
    pw = dict(s[2])
    for b, x in s1[2].items():
        pw[b] = T(pw.get(b, api.number(0)) - x)
    for b, x in pw.items():
        if T(x) == 0:
            continue
        if depends(x, k):
            return None
        rat = rat * b ** x
    classes = []                                 # [(u0, [(shift, exponent)])]
    for u, e in gam.items():
        if e == 0:
            continue
        for u0, items in classes:
            d = integer_value(T(u - u0))
            if d is not None:
                items.append((d, e))
                break
        else:
            classes.append((u, [(0, e)]))
    for u0, items in classes:
        if sum(e for _, e in items) != 0:
            if not depends(u0, k) and all(not depends(T(u0 + d), k) for d, _ in items):
                for d, e in items:
                    rat = rat * api.gamma(T(u0 + d)) ** e
                continue
            return None
        for d, e in items:
            if d:
                rat = rat * poch(u0, d) ** e
    q = T(rat)
    return q if _rational_in(q, k) else None


def combine_similar(e, k):
    """e = sum_i q_i(k) t_i(k) with the hypergeometric terms grouped: [(t_i, q_i)] where every pair of terms in a
    group has a rational quotient (so each group is the single term q_i t_i); None when a term is not a product
    of Gamma-like factors."""
    e = E(e)
    terms = list(e.args) if e.kind == "add" else [e]
    groups = []                                  # [rep, q, members]
    for t in terms:
        if not depends(t, k):
            for g in groups:
                if not depends(g[0], k):
                    g[1] = T(g[1] + t / g[0])
                    break
            else:
                groups.append([t, api.number(1), [t]])
            continue
        for g in groups:
            if not depends(g[0], k):
                continue
            r = similar_quotient(t, g[0], k)
            if r is not None:
                g[1] = T(g[1] + r)
                g[2].append(t)
                break
        else:
            if _gamma_split(t, k) is None:
                return None
            groups.append([t, api.number(1), [t]])
    out = []
    for rep, q, members in groups:
        if T(q) == 0:
            continue
        best = (rep, q)
        if len(members) > 1 or depends(rep, k):
            key = None
            cands = [_strip_number(t) for t in members]
            canon = _canonical_term(rep, k)
            if canon is not None:
                cands.append(canon)
            for tt in cands:
                r = similar_quotient(rep, tt, k)
                if r is None:
                    continue
                qq = T(q * r)
                kk = (_small_poles(T(qq * tt), k), api.leaf_count(qq) + api.leaf_count(tt))
                if key is None or kk < key:
                    key, best = kk, (tt, qq)
        out.append(best)
    return out


def _canonical_term(t, k):
    """The Gamma-product of t with every Gamma argument shifted by an integer to constant part in (0, 1] and
    the constant parts of the exponents dropped (a representative of the similarity class of t), or None."""
    sp = _gamma_split(t, k)
    if sp is None:
        return None
    _, gam, pows = sp
    out = api.number(1)
    for u, e in gam.items():
        uu = T(u)
        terms = list(uu.args) if uu.kind == "add" else [uu]
        q = Fraction(0)
        for x in terms:
            v = _frac(x)
            if v is not None:
                q += v
        from math import ceil
        shift = q - ceil(q) + 1
        out = out * api.gamma(T(uu - _num(q) + _num(shift))) ** e
    for b_, x in pows.items():
        xx = T(x)
        c = api.number(0)
        for y in (xx.args if xx.kind == "add" else [xx]):
            if not depends(y, k):
                c = c + y
        out = out * b_ ** T(xx - c)
    return T(out)


def _strip_number(t):
    """t without its numerical factor."""
    if t.kind == "mul":
        rest = [a for a in t.args if not a.is_number()]
        if len(rest) != len(t.args):
            return T(api.number(1) * _mul(rest))
    return t


def _mul(xs):
    out = api.number(1)
    for x in xs:
        out = out * x
    return out


def _small_poles(e, k) -> int:
    """The number of integers 0..5 where the term e(k) cannot be evaluated as written (0/0, poles)."""
    cnt = 0
    for v in range(6):
        try:
            r = str(T(fold(api.substitute(e, {k: v}))))
            if "zoo" in r or "Indeterminate" in r or "oo" in r:
                cnt += 1
        except (ArithmeticError, ZeroDivisionError, WolfSymbError):
            cnt += 1
    return cnt


# ============================================================================================== rational solutions

def _universal_denominator(qs, n):
    """Abramov's universal denominator U(n) for the rational solutions of sum_j qs[j](n) y(n + j) = r(n)
    (polynomial qs): every rational solution is p(n)/U(n) with a polynomial p."""
    J = len(qs) - 1
    A = api.expand(api.substitute(qs[J], {n: n - J}))
    B = api.expand(qs[0])
    _, fa = _poly_factors(A, n)
    _, fb = _poly_factors(B, n)
    H = set()
    for pa in fa:
        for pb in fb:
            h = _dispersion(pb, pa, n)              # pb(n) = pa(n + h): gcd(A(n), B(n + h)) != 1
            if h is not None:
                H.add(h)
    U = api.number(1)
    for h in sorted(H, reverse=True):
        d = api.gcd_poly(A, api.expand(api.substitute(B, {n: n + h})))
        if not depends(d, n):
            continue
        A = api.expand(T(A / d))
        B = api.expand(T(B / api.substitute(d, {n: n - h})))
        for i in range(h + 1):
            U = U * api.substitute(d, {n: n - i})
    return api.expand(U)


def rational_solution(qs, rhs, n, max_degree: int = 16):
    """A rational y(n) with sum_j qs[j](n) y(n + j) = rhs(n) (qs, rhs polynomials in n), or None (Abramov's
    universal denominator, then a polynomial numerator by undetermined coefficients)."""
    from ..algebra import solve_linear
    qs = [api.expand(q) for q in qs]
    U = _universal_denominator(qs, n)
    Us = [api.expand(api.substitute(U, {n: n + j})) for j in range(len(qs))]
    L = _lcm([u for u in Us if depends(u, n)] or [api.number(1)], n)
    ws = [api.expand(T(q * L / u)) for q, u in zip(qs, Us)]
    rl = api.expand(T(rhs * L))
    for d in range(0, max_degree + 1):
        cs = [api.symbol(f"hgr{i}") for i in range(d + 1)]
        p = sum((c * n ** i for i, c in enumerate(cs)), api.number(0))
        res = api.expand(sum((w * api.substitute(p, {n: n + j}) for j, w in enumerate(ws)), api.number(0)) - rl)
        eqs = [v for v in poly_coeffs(res, n).values() if v != 0]
        if not eqs:
            continue
        try:
            sol = solve_linear(eqs, cs)
        except (WolfSymbError, ZeroDivisionError):
            continue
        if sol.consistent:
            zero = {u: api.number(0) for u in sol.free}
            pv = T(api.substitute(api.substitute(p, dict(sol)), zero))
            return T(pv / U)
    return None


def particular_solution(coeffs, h, n):
    """A particular solution of sum_j coeffs[j](n) y(n + j) = h(n) (rational coeffs) as a sum of rational
    multiples of the hypergeometric terms of h (one rational solution per group of similar terms), or None."""
    groups = combine_similar(h, n)
    if groups is None:
        return None
    total = api.number(0)
    for rep, q in groups:
        t = rep
        try:
            r = term_ratio(t, n) if depends(t, n) else api.number(1)
        except NotHypergeometric:
            return None
        # y = R t: sum_j c_j(n) R(n + j) prod_{i < j} r(n + i) = q(n)
        prods, acc = [], api.number(1)
        for j in range(len(coeffs)):
            prods.append(acc)
            acc = T(acc * api.substitute(r, {n: n + j}))
        rows = [T(c * p) for c, p in zip(coeffs, prods)]
        den = api.number(1)
        for x in rows + [T(q)]:
            d = api.fraction(x)[1]
            if depends(d, n):
                den = _lcm([den, d], n)
        qs = [api.expand(T(x * den)) for x in rows]
        R = rational_solution(qs, api.expand(T(q * den)), n)
        if R is None:
            return None
        total = total + R * t
    return T(total)


# ============================================================================================== products

def _product_closed(rho, n, n0, facts):
    """prod_{m = n0}^{n - 1} rho(m) for a rational rho splitting into linear factors (Gamma functions)."""
    num, den = api.fraction(T(rho))
    ln, an = _linear_factors(num, n)
    ld, ad = _linear_factors(den, n)
    C = T(ln / ld)
    out = C ** (n - n0) if T(C - 1) != 0 else api.number(1)
    for al in an:
        out = out * api.gamma(T(n + al)) / _gamma(T(n0 + al))
    for be in ad:
        out = out * _gamma(T(n0 + be)) / api.gamma(T(n + be))
    return out


# ============================================================================================== sums

def _bound_facts(a, b, k):
    """facts {symbol: lower bound} for a finite sum from a to b with b - a = c s + delta (s a symbol, c a
    positive integer): s is an integer with c s + delta >= 0 (nonempty ranges)."""
    d = T(E(b) - E(a))
    fs = free(d)
    if len(fs) != 1:
        return {}, None
    s = next(iter(fs))
    cs = poly_coeffs(d, s)
    if set(cs) - {0, 1}:
        return {}, None
    c = integer_value(cs.get(1, api.number(0)))
    delta = _frac(cs.get(0, api.number(0)))
    if c is None or c < 1 or delta is None or delta.denominator != 1:
        return {}, None
    lo = -((int(delta)) // c)                 # the smallest s with c s + delta >= 0
    return {s: lo}, s


def _converges(upper, lower, X, facts):
    """True (converges), False (diverges, decided), None (undecided) for pFq(upper; lower; X)."""
    p, q = len(upper), len(lower)
    if _terminating_degree(upper, facts) is not None:
        return True
    if p <= q:
        return True
    xv = None
    if not free(X):
        try:
            xv = complex(api.evaluate(X, backend="arb", digits=30))
        except Exception:  # noqa: BLE001
            xv = None
    if p > q + 1:
        if xv is not None and abs(xv) == 0:
            return True
        return False if xv is not None else None
    if xv is None:
        return None
    if abs(xv) < 1 - 1e-25:
        return True
    if abs(xv) > 1 + 1e-25:
        return False
    s = T(sum(lower, api.number(0)) - sum(upper, api.number(0)))
    if _eq(X, 1):
        if _positive_decided(s, facts):
            return True
        sv = _frac(api.re(s)) if not free(s) else None
        return False if sv is not None else None
    if _positive_decided(T(s + 1), facts):
        return True
    sv = _frac(api.re(s)) if not free(s) else None
    return False if sv is not None else None


def _half_bessel(e):
    """Bessel functions of order +-1/2 as elementary functions (J: sin, cos; I: sinh, cosh), and cos/cosh of
    sqrt(u^2) as cos/cosh(u) (even functions)."""
    from ..definite import rewrite

    def fn(n):
        if n.kind == "call" and n.name in ("besselJ", "besselI") and not n.head.orders:
            nu = _frac(n.args[0])
            if nu in (Fraction(1, 2), Fraction(-1, 2)):
                zz = n.args[1]
                pre = api.sqrt(2 / (api.pi * zz))
                if n.name == "besselJ":
                    return pre * (api.sin(zz) if nu > 0 else api.cos(zz))
                return pre * (api.sinh(zz) if nu > 0 else api.cosh(zz))
        if n.kind == "call" and n.name in ("cos", "cosh") and not n.head.orders:
            u = n.args[0]
            if u.kind == "pow" and _frac(u.args[1]) == Fraction(1, 2):
                inner = u.args[0]
                if inner.kind == "pow" and integer_value(inner.args[1]) == 2:
                    return api.function(n.name, 1)(inner.args[0])
        return n

    def odd(n):
        # g(sqrt(u^2)) / sqrt(u^2) = g(u)/u for an odd g (both sides even in the square root)
        if n.kind != "mul":
            return n
        fs = list(n.args)
        for i, f in enumerate(fs):
            if f.kind == "call" and f.name in _ODD and not f.head.orders and len(f.args) == 1:
                s_ = f.args[0]
                if not (s_.kind == "pow" and _frac(s_.args[1]) == Fraction(1, 2)):
                    continue
                inner = s_.args[0]
                if not (inner.kind == "pow" and integer_value(inner.args[1]) == 2):
                    continue
                u = inner.args[0]
                for j, g in enumerate(fs):
                    if j != i and g.kind == "pow" and g.args[0] == s_ and integer_value(g.args[1]) == -1:
                        rest = [h for t, h in enumerate(fs) if t not in (i, j)]
                        return api.mul(*rest, api.function(f.name, 1)(u), u ** -1) if rest else \
                            api.function(f.name, 1)(u) / u
                    if j != i and g.kind == "pow" and g.args[0] == inner and _frac(g.args[1]) == Fraction(-1, 2):
                        rest = [h for t, h in enumerate(fs) if t not in (i, j)]
                        return api.mul(*rest, api.function(f.name, 1)(u), u ** -1) if rest else \
                            api.function(f.name, 1)(u) / u
        return n

    return rewrite(rewrite(e, fn), odd)


_ODD = ("sin", "sinh", "tan", "tanh", "asin", "asinh", "atan", "atanh", "erf", "erfi")


def _extra_closed(upper, lower, X):
    """Elementary 2F1 values not in hyper_simplify's table: 2F1(1, b; 2; z), 2F1(1, 1; 3/2; z),
    2F1(a, a + 1/2; 1/2; z), 2F1(a, a + 1/2; 3/2; z) (generic parameters)."""
    if len(upper) == 0 and len(lower) == 1 and (_eq(lower[0], api.rational(1, 2)) or _eq(lower[0], api.rational(3, 2))):
        half = _eq(lower[0], api.rational(1, 2))
        u = _square_root(-X)
        if u is not None:                              # X = -u^2: cos(2u), sin(2u)/(2u)
            return api.cos(2 * u) if half else api.sin(2 * u) / (2 * u)
        u = _square_root(X)
        if u is None:
            u = api.sqrt(X)
        return api.cosh(2 * u) if half else api.sinh(2 * u) / (2 * u)
    if len(upper) != 2 or len(lower) != 1:
        return None
    c = lower[0]
    for i in (0, 1):
        a, b = upper[i], upper[1 - i]
        if _eq(c, 2) and _eq(a, 1) and not _eq(b, 1):
            return T((1 - (1 - X) ** (1 - b)) / ((1 - b) * X))
        if _eq(c, api.rational(3, 2)) and _eq(a, 1) and _eq(b, 1):
            sq = api.sqrt(X)
            return api.asin(sq) / (sq * api.sqrt(1 - X))
        if _eq(b, a + api.rational(1, 2)):
            sq = api.sqrt(X)
            if _eq(c, api.rational(1, 2)):
                return ((1 + sq) ** (-2 * a) + (1 - sq) ** (-2 * a)) / 2
            if _eq(c, api.rational(3, 2)) and not _eq(a, api.rational(1, 2)):
                return ((1 + sq) ** (1 - 2 * a) - (1 - sq) ** (1 - 2 * a)) / (2 * (1 - 2 * a) * sq)
    return None


def _square_root(z):
    """u with z = u^2 structurally (c v^(2j) with c a rational square), else None (either sign: used only in
    even functions)."""
    z = T(z)
    q = _frac(z)
    if q is not None:
        if q >= 0:
            from .special import _isqrt
            a, b = _isqrt(q.numerator), _isqrt(q.denominator)
            if a is not None and b is not None:
                return _num(Fraction(a, b))
        return None
    coeff, rest = Fraction(1), api.number(1)
    for f in (z.args if z.kind == "mul" else [z]):
        v = _frac(f)
        if v is not None:
            coeff *= v
            continue
        if f.kind == "pow":
            ex = integer_value(f.args[1])
            if ex is not None and ex % 2 == 0:
                rest = rest * f.args[0] ** (ex // 2)
                continue
        return None
    c = _square_root(_num(coeff)) if coeff >= 0 else None
    return None if c is None else c * rest


def _simplify_heads(e):
    from . import hyper_simplify
    try:
        out = hyper_simplify(e)
    except (WolfSymbError, ArithmeticError, ValueError, TypeError):
        out = e
    try:
        return _half_bessel(out)
    except (WolfSymbError, ArithmeticError, ValueError, TypeError):
        return out


def _has_head(e) -> bool:
    return "hypergeometric" in api.to_text(e)


def _closed_any(up, lo, X, facts):
    """A closed form of pFq(up; lo; X) without hypergeometric heads: a summation theorem, the extra elementary
    table or hyper_simplify; None otherwise."""
    r = closed_pfq(up, lo, X, facts)
    if r is not None:
        return r[0]
    ex = _extra_closed(up, lo, X)
    if ex is not None:
        return ex
    from . import hyper
    v = _simplify_heads(hyper(up, lo, X))
    return None if _has_head(v) else v


def _start(f, k, a, ratio):
    """(a2, t0, extras): sum_{k >= a} f = sum_{j >= 0} u(a2 + j) - extras for the sequence u that follows the
    term ratio, with u(a2) = t0 != 0 and, when one is found within four steps, a natural boundary
    (u(a2 - 1) = 0); None when every term vanishes."""
    num, den = api.fraction(ratio)
    at = lambda p, v: T(api.substitute(p, {k: v}))
    try:
        ta = term_at(f, k, a)
    except (ArithmeticError, ZeroDivisionError):
        ta = None
    if ta is None or ta == 0:
        for j in range(1, 9):
            if at(den, T(E(a) + j - 1)) == 0:
                try:
                    tj = term_at(f, k, T(E(a) + j))
                except (ArithmeticError, ZeroDivisionError):
                    return None
                if tj != 0:
                    return _start(f, k, T(E(a) + j), ratio)
        if ta == 0:
            return "zero"
        return None
    if at(den, T(E(a) - 1)) == 0 and at(num, T(E(a) - 1)) != 0:
        return E(a), ta, api.number(0)
    u, extras, cur = ta, api.number(0), E(a)
    for _ in range(4):
        pk = at(num, T(cur - 1))
        if pk == 0:
            break
        u = T(u * at(den, T(cur - 1)) / pk)
        extras = extras + u
        cur = T(cur - 1)
        if at(den, T(cur - 1)) == 0 and at(num, T(cur - 1)) != 0:
            return cur, u, T(extras)
    return E(a), ta, api.number(0)


def _infinite(f, k, a, ratio):
    """sum_{k >= a} f for a hypergeometric term f."""
    st = _start(f, k, a, ratio)
    if st == "zero":
        return api.number(0)
    if st is None:
        return None
    a2, t0, extras = st
    _, up, lo, X = as_pfq(f, k, a2, ratio, t0=t0)
    conv = _converges(up, lo, X, {})
    if conv is False:
        raise UnsupportedDomainError(f"the sum diverges (the series {len(up)}F{len(lo)} at {api.to_text(X)} does not "
                                     "converge)")
    # Gosper first: a telescoping series has the value -z(a) (z = R t -> 0 when t decays geometrically or faster)
    fast = len(up) <= len(lo)
    if not fast and len(up) == len(lo) + 1 and not free(X):
        try:
            fast = abs(complex(api.evaluate(X, backend="arb", digits=20))) < 1 - 1e-15
        except Exception:  # noqa: BLE001
            fast = False
    if conv is True and fast:
        try:
            R = gosper(f, k, ratio)
        except (NotHypergeometric, WolfSymbError, ArithmeticError):
            R = None
        if R is not None and T(api.substitute(R, {k: k + 1}) * ratio - R - 1) == 0:
            try:
                val = T(-fold(api.substitute(R * f, {k: a})))
            except (ArithmeticError, ZeroDivisionError, WolfSymbError):
                val = None
            if val is not None and _check_infinite(val, f, k, a) is not False:
                return val
    if a2 == E(a) and _check_recognition(f, k, a2, t0, up, lo, X) is False:
        raise UnsupportedDomainError("internal error: the pFq form of the summand does not reproduce its terms "
                                     "(please report)")
    r = closed_pfq(up, lo, X, {})
    if r is not None and _check_closed(r[0], up, lo, X) is not False:
        val = T(t0 * r[0] - extras)
        if r[1] == "gauss" and ASSUME.get():
            val = pretty(val, {})
    else:
        from . import hyper
        ex = _extra_closed(up, lo, X)
        if ex is not None and _check_closed(ex, up, lo, X) is True:
            val = T(t0 * ex - extras)
        else:
            val = t0 * _simplify_heads(hyper(up, lo, X)) - extras
    slow = len(up) == len(lo) + 1 and _eq(X, 1) or (len(up) == len(lo) + 1 and free(X))
    if (extras != 0 or a2 != E(a)) and not slow:
        if _check_infinite(val, f, k, a) is False:
            raise UnsupportedDomainError("internal error: the value of the sum disagrees with the numerical sum "
                                         "(please report)")
    return val


def _finite(f, k, a, b, ratio):
    """sum_{k = a}^{b} f with a symbolic bound."""
    facts, s = _bound_facts(a, b, k)
    if s is None:
        return None
    lo = facts[s]
    definite = depends(f, s)
    st = _start(f, k, a, ratio)
    if st == "zero":
        return api.number(0)
    up = None
    natural = False
    if st is not None:
        a2, t0, extras = st
        try:
            _, up, low, X = as_pfq(f, k, a2, ratio, t0=t0)
        except NotHypergeometric:
            up = None
    if up is not None:
        span = T(E(b) - a2)
        for bump in (0, 2):                     # bump: two small values of s may fail (direct values check them)
            fb = {s: lo + bump}
            for u in up:
                # the series stops at j = -u <= span: -u and span + u nonnegative integers
                if _nonneg_int(T(-u), fb) and _nonneg_int(T(span + u), fb):
                    tail_ok = _eq(span + u, 0) or not any(_int_valued(T(bb + span), fb) for bb in low)
                    if tail_ok:
                        natural = True
                        break
            if natural:
                break
    # 1a. a series that terminates inside the range for every residue class of the bound symbol (binomial(n, 2k):
    #     the term vanishes beyond k = n/2 or (n - 1)/2): the infinite sum (checked on direct values)
    if up is not None and not natural and _terminates_by_classes(up, T(E(b) - a2), s, lo):
        try:
            whole = _infinite(f, k, a, ratio)
        except (UnsupportedDomainError, NotHypergeometric, WolfSymbError, ArithmeticError):
            whole = None
        if whole is not None and not _has_head(whole):
            val = pretty(whole, facts)
            if _check_finite(val, f, k, a, b, s, lo):
                return val
        val = _parity_split(f, k, a, b, s, lo, up)
        if val is not None:
            if definite:                        # the recurrence may give a shorter form (Binet's for Fibonacci)
                alt = _zeilberger_sum(f, s, k, a, b, facts)
                if alt is not None and api.leaf_count(alt) < api.leaf_count(val):
                    return alt
            return val
    # 1. a terminating series that ends inside the range: the whole pFq, closed form by a summation theorem
    if natural:
        starts = [(t0, up, low, X, extras)]
        if extras != 0:
            try:
                ta = term_at(f, k, a)
                if ta != 0:
                    _, up1, low1, X1 = as_pfq(f, k, a, ratio, t0=ta)
                    starts.insert(0, (ta, up1, low1, X1, api.number(0)))
            except (NotHypergeometric, ArithmeticError, ZeroDivisionError):
                pass
        for c0, u1, l1, X1, ex1 in starts:
            r = _closed_any(u1, l1, X1, facts)
            if r is not None:
                val = pretty(T(c0 * r - ex1), facts)
                if _check_finite(val, f, k, a, b, s, lo):
                    return val
    # 2. Gosper (indefinite summation) for a summand free of the bound
    if not definite:
        try:
            R = gosper(f, k, ratio)
        except (NotHypergeometric, WolfSymbError, ArithmeticError):
            R = None
        if R is not None:
            z = R * f
            try:
                val = T(fold(api.substitute(z, {k: E(b) + 1})) - fold(api.substitute(z, {k: a})))
                val = pretty(val, facts)
            except (ArithmeticError, ZeroDivisionError, WolfSymbError):
                val = None
            if val is not None and _check_finite(val, f, k, a, b, s, lo):
                return val
    # 3. Zeilberger for a definite sum (boundary terms included)
    if definite:
        val = _zeilberger_sum(f, s, k, a, b, facts)
        if val is not None:
            return val
    if natural:
        from . import hyper
        val = pretty(t0 * _simplify_heads(hyper(up, low, X)) - extras, facts)
        if _check_finite(val, f, k, a, b, s, lo):
            return val
    # 4. a partial sum of a convergent series: the series minus its tail
    if up is not None and not definite:
        try:
            whole = _infinite(f, k, a, ratio)
            u0, uup, ulo, uX = as_pfq(f, k, E(b) + 1, ratio)
        except (NotHypergeometric, UnsupportedDomainError, WolfSymbError, ArithmeticError):
            return None
        if whole is None:
            return None
        from . import hyper
        val = whole - u0 * hyper(uup, ulo, uX)
        if _check_finite(val, f, k, a, b, s, lo, count=3):
            return val
    return None


def _terminates_by_classes(up, span, s, lo) -> bool:
    """For every residue class of the integer s modulo L (L the lcm of the denominators of s in the upper
    parameters), some upper parameter u is a nonpositive integer with -u <= span (the series stops in the range)."""
    from math import lcm
    L = 1
    for u in up:
        cs = poly_coeffs(T(u), s)
        if not cs or set(cs) - {0, 1}:
            continue
        q = _frac(cs.get(1, api.number(0)))
        if q is None:
            return False
        L = lcm(L, q.denominator)
    if L == 1:
        return False
    t_ = _fresh("hgpar", *up, span)
    for rho in range(L):
        sub = {s: L * t_ + rho}
        # s = L t + rho >= lo (two more values of t are allowed to fail: the closed form is checked on direct sums
        # from s = lo on)
        facts = {t_: -((rho - lo) // L) + 2}
        ok = False
        for u in up:
            uu = T(api.substitute(u, sub))
            if _nonneg_int(T(-uu), facts) and _nonneg_int(T(api.substitute(span, sub) + uu), facts):
                ok = True
                break
        if not ok:
            return False
    return True


def _drop_zero_powers(e, t_):
    """e without its terms carrying a factor 0^(c t) (c > 0): they vanish for t >= 1. (e', dropped)."""
    if e.kind != "add":
        return e, False
    keep, dropped = [], False
    for term in e.args:
        fs = term.args if term.kind == "mul" else [term]
        if any(fc.kind == "pow" and fc.args[0] == 0 and depends(fc.args[1], t_) for fc in fs):
            dropped = True
            continue
        keep.append(term)
    return T(sum(keep, api.number(0))), dropped


def _parity_split(f, k, a, b, s, lo, up):
    """sum_{k=a}^{b(s)} f split by the parity of s: each half summed in closed form (edge terms 0^(2t), which
    vanish for t >= 1, dropped), then joined as (E0 + E1)/2 + (-1)^s (E0 - E1)/2 (one expression when E0 = E1);
    checked on direct values, with piecewise(value, s >= s0) when it holds only from s0 on."""
    t_ = _fresh("hgpar", f, b)
    parts = []
    for rho in (0, 1):
        sub = {s: 2 * t_ + rho}
        fr, br = T(api.substitute(f, sub)), T(api.substitute(E(b), sub))
        try:
            r = hypergeometric_sum(fr, k, a, br)
        except (UnsupportedDomainError, WolfSymbError, ArithmeticError, NotHypergeometric):
            return None
        if r is None or _has_head(r):
            return None
        r, _ = _drop_zero_powers(T(r), t_)
        parts.append(T(api.substitute(r, {t_: (s - rho) / 2})))
    e0, e1 = parts

    def same(nv):
        try:
            return T(fold(api.substitute(e0 - e1, {s: nv}))) == 0
        except (ArithmeticError, ZeroDivisionError, WolfSymbError):
            return False
    if T(e0 - e1) == 0 or all(same(nv) for nv in range(lo + 3, lo + 13)):
        val = e0                                 # the halves agree (an identity of exponential polynomials)
    else:
        val = T((e0 + e1) / 2) + api.number(-1) ** s * T((e0 - e1) / 2)
    val = pretty(val, {s: lo})
    for s0 in range(lo, lo + 4):
        if _check_finite(val, f, k, a, b, s, s0):
            if s0 == lo:
                return val
            return api.piecewise([(val, api.ge(s, s0))], default=api.function("sum", 4)(f, k, a, b))
    return None


def _zeilberger_sum(f, n, k, a, b, facts):
    """sum_{k = a}^{b(n)} F(n, k) by creative telescoping: the recurrence sum_j s_j(n) S(n + j) = h(n) (order
    <= 3; h the boundary terms, checked on direct values) is solved in closed form:

    - order 1 with h != 0: S = P(n) (S(n0) + sum_m h(m)/P(m + 1)) (P the product of the term ratio, the inner sum
      by closed_sum);
    - otherwise S = y_p + sum_i c_i P_i: the hypergeometric solutions P_i of the homogeneous recurrence
      (Petkovšek's Hyper), a particular solution y_p = sum R_j h_j with rational R_j (Abramov's universal
      denominator) for the hypergeometric terms h_j of h, the constants c_i from the initial values;
    - m-fold hypergeometric solutions (m = 2: S(2t + rho) hypergeometric in t, as for sum (-1)^k binomial(n, k)^2),
      guessed from the values on each residue class, written with cos(pi n/2), sin(pi n/2) or (1 +- (-1)^n)/2.

    Every closed form is checked against direct sums."""
    import time as _time
    t_start = _time.perf_counter()
    try:
        z = zeilberger(f, n, k, max_order=3, budget=1.5)
    except (NotHypergeometric, WolfSymbError, ArithmeticError, ZeroDivisionError):
        return None
    if z is None:
        return None
    coeffs, R = z
    J = len(coeffs) - 1
    lo = facts[n]
    vals = {}
    for nv in range(lo, lo + J + 12):
        v = _direct(f, k, a, b, n, nv)
        if v is None:
            return None
        vals[nv] = v

    def residual(nv):
        try:
            return T(sum((api.substitute(c, {n: nv}) * vals[nv + j] for j, c in enumerate(coeffs)), api.number(0)))
        except (ArithmeticError, ZeroDivisionError, WolfSymbError):
            return None

    res = [residual(nv) for nv in range(lo, lo + 10)]
    homogeneous = all(r is not None and r == 0 for r in res[2:])
    h = None
    if not homogeneous:
        h = _boundary_terms(f, R, coeffs, n, k, a, b)
        if h is None:
            return None
        hs = _simplify_similar(h, n)
        checked = 0
        for nv, r in zip(range(lo, lo + 10), res):
            if r is None:
                continue
            try:
                hv = T(fold(api.substitute(hs, {n: nv})))
            except (ArithmeticError, ZeroDivisionError, WolfSymbError):
                continue
            if "zoo" in str(hv) or "Indeterminate" in str(hv):
                continue
            if T(hv - r) != 0:
                return None
            checked += 1
        if checked < 4:
            return None
        h = hs
    while len(coeffs) > 1 and T(coeffs[0]) == 0:   # sum_{j >= 1}: a recurrence for S(n + 1)
        coeffs = [T(api.substitute(c, {n: n - 1})) for c in coeffs[1:]]
        if h is not None:
            h = _simplify_similar(api.substitute(h, {n: n - 1}), n)
        lo += 1
        J -= 1
    if J == 0:
        if h is None:
            return None
        val = pretty(_simplify_similar(T(h / coeffs[0]), n), facts)
        return _accept(val, f, k, a, b, n, facts[n], lo, facts)
    den = api.number(1)
    for c in coeffs:
        den = den * api.fraction(T(c))[1]
    poly = [api.expand(T(c * den)) for c in coeffs]
    try:
        rhos = hyper_solutions(poly, n)
    except (WolfSymbError, ArithmeticError, ZeroDivisionError, NotHypergeometric):
        rhos = []
    # 1. order 1, inhomogeneous: the summation formula
    if J == 1 and not homogeneous:
        val = _first_order_inhomogeneous(f, n, k, a, b, facts, coeffs, h, vals, lo)
        if val is not None:
            return val
    # 2. hypergeometric basis plus a particular solution, constants from the initial values
    val = _fit_solution(f, n, k, a, b, facts, coeffs, h, rhos, vals, lo)
    if val is not None:
        return val
    # 3. 2-fold hypergeometric solutions (homogeneous recurrences)
    if homogeneous and J >= 2 and _time.perf_counter() - t_start < 3:
        val = _two_fold(f, n, k, a, b, facts, lo)
        if val is not None:
            return val
    return None


def _simplify_similar(e, n):
    """e with its similar hypergeometric terms (rational quotients) merged into one term each."""
    try:
        groups = combine_similar(api.expand(E(e)), n)
    except (WolfSymbError, ArithmeticError, ZeroDivisionError, NotHypergeometric):
        groups = None
    if not groups:
        return T(e)
    parts = []
    for rep, q in groups:
        try:
            qf = api.factor(T(q))
        except (WolfSymbError, ArithmeticError):
            qf = T(q)
        parts.append(qf * rep)
    new = parts[0] if len(parts) == 1 else api.add(*parts)
    old = T(e)
    return new if api.leaf_count(new) < api.leaf_count(old) else old


def _start_index(rhos, n, lo):
    """The smallest n0 >= lo beyond the integer roots of the numerators and denominators of the ratios."""
    n0 = lo
    for rho in rhos:
        num, dn = api.fraction(T(rho))
        try:
            roots = []
            for p in (num, dn):
                roots += _linear_factors(p, n)[1]
        except NotHypergeometric:
            return None
        for al in roots:
            q = _frac(al)
            if q is not None and q.denominator == 1:
                n0 = max(n0, int(-q) + 1)
    return n0


def _accept(val, f, k, a, b, n, lo, n0, facts):
    """val when it reproduces the direct sums from lo on (or from n0 on: piecewise), else None."""
    if _check_finite(val, f, k, a, b, n, lo):
        return val
    if n0 > lo and _check_finite(val, f, k, a, b, n, n0):
        return api.piecewise([(val, api.ge(n, n0))], default=api.function("sum", 4)(f, k, a, b))
    return None


def _first_order_inhomogeneous(f, n, k, a, b, facts, coeffs, h, vals, lo):
    rho = T(-coeffs[0])
    n0 = _start_index([rho], n, lo)
    if n0 is None or n0 > lo + 3 or n0 not in vals:
        return None
    try:
        P = _product_closed(rho, n, n0, facts)
    except NotHypergeometric:
        return None
    m = _fresh("hgm", f, h, P)
    Pm1 = api.substitute(P, {n: m + 1})
    from ..summation import closed_sum
    try:
        inner = closed_sum(T(api.substitute(h, {n: m}) / Pm1), m, api.number(n0), n - 1)
    except (WolfSymbError, ArithmeticError, ZeroDivisionError):
        return None
    val = pretty(_simplify_similar(T(P * (vals[n0] + inner)), n), facts)
    return _accept(val, f, k, a, b, n, lo, n0, facts)


def _fit_solution(f, n, k, a, b, facts, coeffs, h, rhos, vals, lo):
    """S = y_p + sum_i c_i P_i fitted to the initial values (see _zeilberger_sum)."""
    from ..algebra import solve_linear
    yp = api.number(0)
    if h is not None and T(h) != 0:
        try:
            yp = particular_solution(coeffs, h, n)
        except (WolfSymbError, ArithmeticError, ZeroDivisionError, NotHypergeometric):
            yp = None
        if yp is None:
            return None
    n0 = _start_index(rhos, n, lo)
    if n0 is None or n0 > lo + 4:
        return None
    Ps, pvals = [], []
    top = max(vals)
    for rho in rhos:
        try:
            P = _product_closed(rho, n, n0, facts)
            seq, cur = {n0: api.number(1)}, api.number(1)
            for nv in range(n0, top):           # exact values P(n0) = 1, P(n + 1) = rho(n) P(n)
                cur = T(cur * api.substitute(rho, {n: nv}))
                seq[nv + 1] = cur
        except (NotHypergeometric, ArithmeticError, ZeroDivisionError, WolfSymbError):
            continue
        Ps.append(P)
        pvals.append(seq)
    if not Ps and T(yp) == 0:
        return None
    cs = [api.symbol(f"hgfit{i}") for i in range(len(Ps))]
    eqs, used = [], 0
    for nv in sorted(vals):
        if nv < n0:
            continue
        try:
            row = [sq[nv] for sq in pvals]
            ypv = T(fold(api.substitute(yp, {n: nv})))
        except (ArithmeticError, ZeroDivisionError, WolfSymbError):
            continue
        if any("zoo" in str(x) or "Indeterminate" in str(x) for x in row + [ypv]):
            continue
        eqs.append(T(sum((c * x for c, x in zip(cs, row)), api.number(0)) + ypv - vals[nv]))
        used += 1
    if used < len(cs) + 2:
        return None
    if cs:
        try:
            sol = solve_linear(eqs, cs)
        except (WolfSymbError, ZeroDivisionError):
            return None
        if not sol.consistent:
            return None
        zero = {u: api.number(0) for u in sol.free}
        cv = [T(api.substitute(sol.get(c, c), zero)) for c in cs]
    else:
        if any(T(e) != 0 for e in eqs):
            return None
        cv = []
    val = T(yp + sum((c * P for c, P in zip(cv, Ps)), api.number(0)))
    val = pretty(_simplify_similar(val, n), facts)
    return _accept(val, f, k, a, b, n, lo, n0, facts)


def _guess_ratio(seq, t, max_degree=4):
    """A rational r(t) with seq[i + 1] = r(t0 + i) seq[i] for the exact values seq (t0 = 0), fitted with numerator
    and denominator of degree <= max_degree and confirmed on the remaining values; None otherwise."""
    from ..algebra import solve_linear
    rs = [(i, T(seq[i + 1] / seq[i])) for i in range(len(seq) - 1) if seq[i] != 0]
    if len(rs) != len(seq) - 1:
        return None
    for d in range(0, max_degree + 1):
        need = 2 * d + 2
        if len(rs) < need + 2:
            break
        ps = [api.symbol(f"hgp{i}") for i in range(d + 1)]
        qs = [api.symbol(f"hgq{i}") for i in range(d + 1)]
        P = sum((c * t ** i for i, c in enumerate(ps)), api.number(0))
        Q = sum((c * t ** i for i, c in enumerate(qs)), api.number(0))
        eqs = [T(api.substitute(P, {t: i}) - r * api.substitute(Q, {t: i})) for i, r in rs[:need]]
        eqs.append(qs[-1] - 1)
        try:
            sol = solve_linear(eqs, ps + qs)
        except (WolfSymbError, ZeroDivisionError):
            continue
        if not sol.consistent:
            continue
        zero = {u: api.number(0) for u in sol.free}
        Pv = T(api.substitute(api.substitute(P, dict(sol)), zero))
        Qv = T(api.substitute(api.substitute(Q, dict(sol)), zero))
        if Qv == 0:
            continue
        r = T(Pv / Qv)
        try:
            if all(T(api.substitute(r, {t: i}) - ri) == 0 for i, ri in rs):
                return r
        except (ArithmeticError, ZeroDivisionError, WolfSymbError):
            continue
    return None


def _two_fold(f, n, k, a, b, facts, lo, m=2):
    """S(n) with S(m t + rho) hypergeometric in t for each residue rho (guessed from direct values, checked)."""
    t_ = _fresh("hgtf", f, b)
    parts = []
    L = 13
    for rho in range(m):
        t0 = -((rho - lo) // m)                  # the smallest t with m t + rho >= lo
        seq = []
        for i in range(L):
            v = _direct(f, k, a, b, n, m * (t0 + i) + rho)
            if v is None:
                return None
            seq.append(v)
        if all(v == 0 for v in seq):
            parts.append(None)
            continue
        if any(v == 0 for v in seq):
            return None
        r = _guess_ratio(seq, t_)
        if r is None:
            return None
        r = T(api.substitute(r, {t_: t_ - t0}))
        try:
            Y = T(seq[0] * _product_closed(r, t_, t0, {t_: t0}))
        except NotHypergeometric:
            return None
        parts.append(T(api.substitute(Y, {t_: (n - rho) / m})))
    if m != 2:
        return None
    even, odd = parts
    sgn = api.number(-1) ** n
    half = lambda e: T(e / 2)

    def signed(Y, shift, trig):
        """Y with a factor (-1)^((n - shift)/2): (factor-free part, True) to write with cos/sin."""
        if Y is None:
            return None
        for fac in (Y.args if Y.kind == "mul" else [Y]):
            if fac.kind == "pow" and T(fac.args[1] - (n - shift) / 2) == 0:
                c = _frac(fac.args[0])
                if c is not None and c < 0:          # c^((n - s)/2) = (-1)^((n - s)/2) |c|^((n - s)/2)
                    rest = T(Y / fac)
                    if c != -1:
                        rest = rest * _num(-c) ** fac.args[1]
                    return T(rest) * trig
        return None

    terms = []
    if even is not None:
        alt = signed(even, 0, api.cos(api.pi * n / 2))
        terms.append(alt if alt is not None else half(1 + sgn) * even)
    if odd is not None:
        alt = signed(odd, 1, api.sin(api.pi * n / 2))
        terms.append(alt if alt is not None else half(1 - sgn) * odd)
    val = pretty(T(sum(terms, api.number(0))), facts)
    return _accept(val, f, k, a, b, n, lo, lo + 2, facts)


def _boundary_terms(f, R, coeffs, n, k, a, b):
    """h(n) = G(n, b(n) + 1) - G(n, a) + sum_{j >= 1} s_j sum_{k = b(n)+1}^{b(n+j)} F(n + j, k), G = R F."""
    try:
        G = lambda kk: T(fold(api.substitute(R, {k: kk}) * api.substitute(f, {k: kk})))
        h = G(T(E(b) + 1)) - G(E(a))
        for j, c in enumerate(coeffs):
            if j == 0:
                continue
            d = integer_value(T(api.substitute(E(b), {n: n + j}) - E(b)))
            if d is None or d < 0:
                return None
            Fj = api.substitute(f, {n: n + j})
            for i in range(1, d + 1):
                h = h + c * fold(api.substitute(Fj, {k: T(E(b) + i)}))
        return T(h)
    except (ArithmeticError, ZeroDivisionError, WolfSymbError):
        return None


def _direct(f, k, a, b, n, nv):
    A = integer_value(T(api.substitute(E(a), {n: nv})))
    B = integer_value(T(api.substitute(E(b), {n: nv})))
    if A is None or B is None:
        return None
    fn = api.substitute(f, {n: nv})
    s = api.number(0)
    try:
        for kk in range(A, B + 1):
            s = s + term_at(fn, k, kk)
    except (ArithmeticError, WolfSymbError):
        return None
    return T(s)


def hypergeometric_sum(f, k, a, b):
    """sum_{k = a}^{b} f for a hypergeometric term f (b symbolic or oo): a closed form, the pFq head, or None
    when f is not a hypergeometric term or nothing applies. Raises UnsupportedDomainError for a divergent
    infinite sum (decided)."""
    f = E(f)
    if f.kind == "add":
        hit = _sum_similar_groups(f, k, a, b)
        if hit is not None:
            return hit
        parts = []
        for t in f.args:
            r = hypergeometric_sum(t, k, a, b) if depends(t, k) else _constant_sum(t, a, b)
            if r is None:
                return None
            parts.append(r)
        return T(sum(parts, api.number(0)))
    try:
        ratio = term_ratio(f, k)
    except NotHypergeometric:
        return None
    try:
        if _is_inf(b):
            return _infinite(f, k, a, ratio)
        return _finite(f, k, a, b, ratio)
    except NotHypergeometric:
        return None


def _sum_similar_groups(f, k, a, b):
    """A sum of hypergeometric terms that are rational multiples of each other, summed as one term R(k) t(k)
    per group (Gosper on the combined term: sum (n - 2k) binomial(n, k) telescopes, its two parts do not);
    None when nothing merges or a group has no closed form without hypergeometric heads."""
    try:
        groups = combine_similar(f, k)
    except (WolfSymbError, ArithmeticError, ZeroDivisionError, NotHypergeometric):
        return None
    if not groups or len(groups) >= len(f.args):
        return None
    out = []
    for rep, q in groups:
        t = T(q * rep)
        if t.kind == "add" and depends(t, k):
            num, den = api.fraction(t)
            t = api.mul(api.factor(num), 1 / den) if num.kind == "add" else t
            if t.kind == "add":
                return None
        try:
            r = hypergeometric_sum(t, k, a, b) if depends(t, k) else _constant_sum(t, a, b)
        except UnsupportedDomainError:
            return None
        if r is None or _has_head(r):
            return None
        out.append(r)
    return T(sum(out, api.number(0)))


def _constant_sum(t, a, b):
    if _is_inf(b):
        return None if t != 0 else api.number(0)
    return T(t * (E(b) - E(a) + 1))


# ============================================================================================== linear ODEs
#
# ode_basis([c_0, ..., c_r], x): r independent solutions of sum_i c_i(x) y^(i)(x) = 0 (rational c_i) in the
# hypergeometric heads, or None. Routes, each answer checked by substitution at sample points:
#
#   A. θ-form with two powers of x: x^-e0 L = Q0(θ) + x^m Q1(θ) after a gauge y = x^rho u is the generalized
#      hypergeometric operator in X = kappa x^m (also after x -> x - x0 for a finite singular point x0, after
#      x -> 1/x, and for second order after an exponential gauge y = exp(lambda x) u); the local solutions at
#      0 are x^rho_j pFq(a(rho_j); b(rho_j); X) for the indicial roots rho_j;
#   B. second order with exactly three regular singular points (Riemann's P-equation): the Möbius map
#      t = (x - s1)(s2 - s3)/((x - s3)(s2 - s1)) and the gauge t^alpha1 (1 - t)^beta1 give Gauss's equation.
#
# Degenerate (resonant) second-order cases take a Frobenius-correct second solution: for Gauss's equation the
# local basis at 1 or at infinity, or the holomorphic solution at 1 (which carries the logarithm at 0); for
# Kummer's equation U(a, b, X) (or exp(X) U(b - a, b, -X)); for 0F1 the Bessel K (Y) function. Independence is
# checked through the Wronskian at a sample point.


def _ff(th, i):
    out = api.number(1)
    for j in range(i):
        out = out * (th - j)
    return out


def _poly_coefficients(coeffs, x):
    """[c_i] as polynomials in x (common denominator cleared), or None."""
    cs = [T(c) for c in coeffs]
    den = api.number(1)
    for c in cs:
        d = api.fraction(c)[1]
        den = T(den * d / _pgcd(den, d, x))
    out = []
    for c in cs:
        p = T(c * den)
        n_, d_ = api.fraction(p)
        if depends(d_, x):
            return None
        try:
            poly_coeffs(n_, x)
        except (WolfSymbError, ValueError, TypeError):
            return None
        out.append(api.expand(p))
    return out


def _pgcd(a, b, x):
    try:
        g = api.gcd_poly(api.expand(a), api.expand(b))
        return g if g != 0 else api.number(1)
    except Exception:  # noqa: BLE001
        return api.number(1)


def _theta_form(polys, x):
    """{e: Q_e(θ)} with L = sum_e x^e Q_e(θ) (θ = x d/dx) for polynomial coefficients."""
    th = api.symbol("hgth")
    Q = {}
    for i, c in enumerate(polys):
        for j, cij in poly_coeffs(c, x).items():
            e = j - i
            Q[e] = Q.get(e, api.number(0)) + cij * _ff(th, i)
    return {e: api.expand(q) for e, q in Q.items() if api.expand(q) != 0}, th


def _roots(poly, th):
    """(lead, [roots]) of a polynomial in th (linear and quadratic factors), or None."""
    try:
        lead, alphas = _linear_factors(poly, th)
    except NotHypergeometric:
        return None
    return lead, [T(-al) for al in alphas]


def _is_int(e) -> bool:
    q = _frac(e)
    return q is not None and q.denominator == 1


def _nonpos(e) -> bool:
    q = _frac(e)
    return q is not None and q.denominator == 1 and q <= 0


def _theta_solutions(Q0, Q1, th, m, r):
    """For x^-e0 L = Q0(θ) + x^m Q1(θ): (X-coefficient kappa, [(rho, upper, lower)]) for the local solutions
    x^rho pFq(upper; lower; kappa x^m) at 0, or None."""
    rq0 = _roots(Q0, th)
    rq1 = _roots(Q1, th)
    if rq0 is None or rq1 is None:
        return None
    l0, rho_s = rq0
    l1, sig_s = rq1
    if len(rho_s) != r:
        return None
    p, q = len(sig_s), len(rho_s) - 1
    kappa = T(-l1 * api.number(m) ** p / (l0 * api.number(m) ** (q + 1)))
    out = []
    for i, rho in enumerate(rho_s):
        lower = [T(1 + (rho - rj) / m) for j, rj in enumerate(rho_s) if j != i]
        upper = [T((rho - s_) / m) for s_ in sig_s]
        out.append((rho, upper, lower))
    return kappa, out


def _wronskian_ok(sols, x, params, at):
    """The Wronskian of sols at x = at (params substituted) is numerically nonzero."""
    r = len(sols)
    rows = []
    try:
        for i in range(r):
            rows.append([complex(api.evaluate(api.substitute(api.diff(s, x, i) if i else s, {**params, x: at}),
                                              backend="arb", digits=25)) for s in sols])
    except Exception:  # noqa: BLE001
        return False
    import mpmath as mp
    M = mp.matrix(rows)
    d = complex(mp.det(M))
    scale = 1.0
    for row in rows:
        scale *= max(abs(v) for v in row) or 1.0
    return abs(d) > 1e-12 * scale


def _residual_ok(coeffs, y, x, params, points):
    """sum c_i y^(i) vanishes numerically at the points (parameters substituted)."""
    ders = [y] + [api.diff(y, x, i) for i in range(1, len(coeffs))]
    good = 0
    for pt in points:
        vals = {**params, x: pt}
        try:
            terms = [complex(api.evaluate(api.substitute(c * d, vals), backend="arb", digits=30))
                     for c, d in zip(coeffs, ders)]
        except Exception:  # noqa: BLE001
            continue
        tot = sum(terms)
        scale = max([abs(t) for t in terms] + [1e-30])
        if abs(tot) > 1e-15 * scale:
            return False
        good += 1
    return good >= 2


def residual_zero(residual, x, points=None) -> bool:
    """A residual (sum of terms) vanishes numerically at sample points inside |x| < 1 (other symbols at rational
    sample values): at least two points evaluate and none fails, relative to the sizes of the terms."""
    params = _sample_params([residual], [x])
    points = points or [api.rational(1, 9), api.rational(2, 7), api.rational(3, 11), api.rational(5, 13)]
    if residual.kind != "add":
        num = api.fraction(residual)[0]
        if num.kind != "add":
            num = api.expand(num)
        residual = num
    terms = list(residual.args) if residual.kind == "add" else [residual]
    good = 0
    for pt in points:
        vals = {**params, x: pt}
        try:
            vs = [complex(api.evaluate(api.substitute(t, vals), backend="arb", digits=30)) for t in terms]
        except Exception:  # noqa: BLE001
            continue
        if abs(sum(vs)) > 1e-15 * max([abs(v) for v in vs] + [1e-30]):
            return False
        good += 1
    return good >= 2


def _check_basis(coeffs, sols, x, points=None):
    params = _sample_params(list(coeffs) + list(sols), [x])
    points = points or [api.rational(2, 7), api.rational(3, 11), api.rational(5, 13), api.rational(1, 9)]
    if not all(_residual_ok(coeffs, s, x, params, points) for s in sols):
        return False
    return any(_wronskian_ok(sols, x, params, pt) for pt in points[:3])


def _F(up, lo, X):
    from . import hyper
    return hyper(up, lo, X)


def _gauss_candidates(a, b, c, X):
    """Pairs of solutions of Gauss's equation in X, preferred first (validity decided on exact numbers)."""
    F = lambda aa, bb, cc, zz: api.hypergeometric2F1(aa, bb, cc, zz)
    out = []
    if not _is_int(c):
        out.append([F(a, b, c, X), X ** (1 - c) * F(a - c + 1, b - c + 1, 2 - c, X)])
    if not _is_int(T(c - a - b)):
        out.append([F(a, b, T(a + b - c + 1), 1 - X), (1 - X) ** T(c - a - b) * F(T(c - a), T(c - b), T(c - a - b + 1), 1 - X)])
    if not _is_int(T(a - b)):
        out.append([X ** (-a) * F(a, T(a - c + 1), T(a - b + 1), 1 / X), X ** (-b) * F(b, T(b - c + 1), T(b - a + 1), 1 / X)])
    y0 = F(a, b, c, X) if not _nonpos(c) else X ** (1 - c) * F(T(a - c + 1), T(b - c + 1), T(2 - c), X)
    for y1 in ([F(a, b, T(a + b - c + 1), 1 - X)] if not _nonpos(T(a + b - c + 1)) else []) + \
              ([(1 - X) ** T(c - a - b) * F(T(c - a), T(c - b), T(c - a - b + 1), 1 - X)] if not _nonpos(T(c - a - b + 1)) else []) + \
              ([X ** (-a) * F(a, T(a - c + 1), T(a - b + 1), 1 / X)] if not _nonpos(T(a - b + 1)) else []) + \
              ([X ** (-b) * F(b, T(b - c + 1), T(b - a + 1), 1 / X)] if not _nonpos(T(b - a + 1)) else []):
        out.append([y0, y1])
    return out


def _kummer_candidates(a, b, X):
    M = lambda aa, bb, zz: api.hypergeometric1F1(aa, bb, zz)
    U = lambda aa, bb, zz: api.hypergeometricU(aa, bb, zz)
    out = []
    y0 = M(a, b, X) if not _nonpos(b) else X ** (1 - b) * M(T(a - b + 1), T(2 - b), X)
    if not _is_int(b):
        out.append([M(a, b, X), X ** (1 - b) * M(T(a - b + 1), T(2 - b), X)])
    out.append([y0, U(a, b, X)])
    out.append([y0, api.exp(X) * U(T(b - a), b, -X)])
    return out


def _bessel_candidates(b, X):
    out = []
    if not _is_int(b):
        out.append([api.hypergeometric0F1(b, X), X ** (1 - b) * api.hypergeometric0F1(T(2 - b), X)])
    nu = T(b - 1)
    from .special import _looks_negative, _neg_square
    u = _neg_square(X)
    if u is not None or _looks_negative(X):
        s = u if u is not None else api.sqrt(-X)
        out.append([s ** (-nu) * api.besselJ(nu, 2 * s), s ** (-nu) * api.besselY(nu, 2 * s)])
    else:
        s = _square_root(X) or api.sqrt(X)
        out.append([s ** (-nu) * api.besselI(nu, 2 * s), s ** (-nu) * api.besselK(nu, 2 * s)])
    return out


def _std_candidates(upper, lower, X):
    p, q = len(upper), len(lower)
    if (p, q) == (2, 1):
        return _gauss_candidates(upper[0], upper[1], lower[0], X)
    if (p, q) == (1, 1):
        return _kummer_candidates(upper[0], lower[0], X)
    if (p, q) == (0, 1):
        return _bessel_candidates(lower[0], X)
    return []


def _route_theta(coeffs, x, polys=None, xmap=None, gauge=api.number(1)):
    """Route A on the coefficient list (already in the working variable x). xmap: substitution giving x in terms
    of the user's variable for the final answer (applied by the caller)."""
    polys = polys or _poly_coefficients(coeffs, x)
    if polys is None:
        return None
    r = len(polys) - 1
    Q, th = _theta_form(polys, x)
    if len(Q) != 2:
        return None
    e0, e1 = sorted(Q)
    m = e1 - e0
    for Q0, Q1, inv in ((Q[e0], Q[e1], False), (api.expand(api.substitute(Q[e1], {th: -th})),
                                                 api.expand(api.substitute(Q[e0], {th: -th})), True)):
        res = _theta_solutions(Q0, Q1, th, m, r)
        if res is None:
            continue
        kappa, sols = res
        w = 1 / x if inv else x
        X = T(kappa * w ** m)
        cands = []
        # the generic local basis
        if all(not any(_nonpos(b_) for b_ in lo) for _, _, lo in sols):
            cands.append([w ** rho * _F(up, lo, X) for rho, up, lo in sols])
        if r == 2:
            # the root with the larger real part (lower parameter >= 1 when the difference is an integer)
            rho, up, lo = max(sols, key=lambda s_: (_frac(api.re(s_[2][0])) or 0) if not free(s_[2][0]) else 0)
            for pair in _std_candidates(up, lo, X):
                cands.append([w ** rho * y for y in pair])
        for basis in cands:
            if _check_basis(coeffs, basis, x):
                return basis
    return None


def _singular_points(p1, p0, x):
    """Finite singular points (roots of the denominators of p1, p0; linear and quadratic factors)."""
    pts = []
    for c in (p1, p0):
        d = api.fraction(T(c))[1]
        if not depends(d, x):
            continue
        try:
            _, alphas = _linear_factors(d, x)
        except NotHypergeometric:
            return None
        for al in alphas:
            pt = T(-al)
            if all(not _eq(pt, o) for o in pts):
                pts.append(pt)
    return sorted(pts, key=lambda p_: (_frac(p_) is None, _frac(p_) or 0))


def _limit_at(e, x, pt):
    """The value of a rational function at x = pt (None when infinite)."""
    num, den = api.fraction(T(e))
    dv = T(api.substitute(den, {x: pt}))
    if dv == 0:
        nv = T(api.substitute(num, {x: pt}))
        if nv == 0:
            # cancel the common factor
            g = T(e)
            return None if api.fraction(g)[1] == den else _limit_at(g, x, pt)
        return None
    return T(api.substitute(num, {x: pt}) / dv)


def _route_riemann(coeffs, x):
    """Route B for second order: three regular singular points -> Gauss's equation."""
    c0, c1, c2 = [T(c) for c in coeffs]
    p1, p0 = T(c1 / c2), T(c0 / c2)
    pts = _singular_points(p1, p0, x)
    if pts is None:
        return None
    th = api.symbol("hgrho")
    exps = []
    for s_ in pts:
        P = _limit_at(T((x - s_) * p1), x, s_)
        Qv = _limit_at(T((x - s_) ** 2 * p0), x, s_)
        if P is None or Qv is None:
            return None                        # irregular
        rr = _roots(api.expand(th * (th - 1) + P * th + Qv), th)
        if rr is None or len(rr[1]) != 2:
            return None
        exps.append((s_, rr[1]))
    # infinity
    w = api.symbol("hgw")
    pinf = T(2 / w - api.substitute(p1, {x: 1 / w}) / w ** 2)
    qinf = T(api.substitute(p0, {x: 1 / w}) / w ** 4)
    ord_inf = _limit_at(pinf, w, api.number(0)) is not None and _limit_at(qinf, w, api.number(0)) is not None
    if not ord_inf:
        P = _limit_at(T(w * pinf), w, api.number(0))
        Qv = _limit_at(T(w ** 2 * qinf), w, api.number(0))
        if P is None or Qv is None:
            return None
        rr = _roots(api.expand(th * (th - 1) + P * th + Qv), th)
        if rr is None or len(rr[1]) != 2:
            return None
        exps.append((None, rr[1]))
    if len(exps) != 3:
        return None
    exps.sort(key=lambda e_: e_[0] is None)          # infinity last (s3)
    (s1, al), (s2, be), (s3, ga) = exps
    if s3 is None:
        t = T((x - s1) / (s2 - s1))
    else:
        t = T((x - s1) * (s2 - s3) / ((x - s3) * (s2 - s1)))
    for a1, a2 in ((al[0], al[1]), (al[1], al[0])):
        b1 = be[0]
        a_ = T(ga[0] + a1 + b1)
        b_ = T(ga[1] + a1 + b1)
        c_ = T(1 - (a2 - a1))
        if _nonpos(c_):
            continue
        pre = t ** a1 * (1 - t) ** b1
        for pair in _gauss_candidates(a_, b_, c_, t):
            basis = [pre * y for y in pair]
            if _check_basis(coeffs, basis, x):
                return basis
    return None


def _shift_coeffs(coeffs, x, x0):
    return [T(api.substitute(c, {x: x + x0})) for c in coeffs]


def _exp_gauge(coeffs, x, lam):
    """Coefficients for u with y = exp(lam x) u (second order)."""
    c0, c1, c2 = coeffs
    return [T(c0 + lam * c1 + lam ** 2 * c2), T(c1 + 2 * lam * c2), c2]


def ode_basis(coeffs, x):
    """r independent solutions of sum_i coeffs[i](x) y^(i)(x) = 0 (rational coefficients) in hypergeometric
    heads (and Bessel functions in degenerate 0F1 cases), each checked by substitution, or None. Heads with a
    closed form (hyper_simplify) are rewritten when the rewritten basis passes the same check."""
    basis = _ode_basis(coeffs, x)
    if basis is None:
        return None
    try:
        simp = [_simplify_heads(y) for y in basis]
        if any(a_ != b_ for a_, b_ in zip(simp, basis)) and _check_basis([T(c) for c in coeffs], simp, x):
            return simp
    except (WolfSymbError, ArithmeticError, ZeroDivisionError, ValueError, TypeError):
        pass
    return basis


def _ode_basis(coeffs, x):
    coeffs = [T(c) for c in coeffs]
    r = len(coeffs) - 1
    if r < 1 or any(not _rational_in(c, x) for c in coeffs):
        return None
    try:
        basis = _route_theta(coeffs, x)
        if basis is not None:
            return basis
        if r == 2:
            basis = _route_riemann(coeffs, x)
            if basis is not None:
                return basis
        c_r = coeffs[-1]
        pts = _singular_points(T(coeffs[-2] / c_r), T(coeffs[0] / c_r), x) or []
        for x0 in pts:
            if x0 == 0:
                continue
            sc = _shift_coeffs(coeffs, x, x0)
            b2 = _route_theta(sc, x)
            if b2 is not None:
                basis = [api.substitute(y, {x: x - x0}) for y in b2]
                if _check_basis(coeffs, basis, x):
                    return basis
        if r == 2:
            p1, p0 = T(coeffs[1] / coeffs[2]), T(coeffs[0] / coeffs[2])
            P = _limit_at(api.substitute(p1, {x: 1 / x}), x, api.number(0))
            Qv = _limit_at(api.substitute(p0, {x: 1 / x}), x, api.number(0))
            if P is not None and Qv is not None:
                lam_s = _roots(api.expand(x ** 2 + P * x + Qv), x)
                for lam in (lam_s[1] if lam_s else []):
                    if lam == 0:
                        continue
                    gc = _exp_gauge(coeffs, x, lam)
                    for x0 in [api.number(0)] + [p for p in pts if p != 0]:
                        sc = _shift_coeffs(gc, x, x0) if x0 != 0 else gc
                        b2 = _route_theta(sc, x)
                        if b2 is None:
                            continue
                        basis = [api.exp(lam * x) * api.substitute(y, {x: x - x0}) for y in b2]
                        if _check_basis(coeffs, basis, x):
                            return basis
    except (WolfSymbError, ArithmeticError, ZeroDivisionError, ValueError, TypeError, NotHypergeometric):
        return None
    return None


# ============================================================================================== integrals
#
# integrate_hypergeometric(f, x): an antiderivative of C x^alpha (A + B x^beta)^gamma (incomplete Beta:
# x^(alpha+1)/(alpha+1) 2F1(-gamma, s; s + 1; -B x^beta/A), s = (alpha + 1)/beta) or of
# C (a + b x)^alpha (c + d x)^gamma (by u = a + b x), checked by differentiation at sample points. Called by
# risch.decide when the elementary and special-function stages found nothing.
#
# definite_route(prob) (definite.py, late chain, before D5): Euler integrals over a finite interval
# [l, u] of C (x - l)^p (u - x)^q (e + f x)^r -> h^(p+q+1) B(p+1, q+1) 2F1(-r, p+1; p+q+2; z) and with
# exp(lambda x) in place of the linear factor -> 1F1; over (0, oo): x^(nu-1) (beta + x)^(-mu) (gamma + x)^(-rho)
# -> Beta * 2F1 (G&R 3.197.1), x^(s-1) exp(-p x) (e + c x)^r -> Gamma(s) U (Laplace type). Every convergence
# condition (the strip Re p > -1, Re q > -1, Re nu > 0, ...) is decided at the sample point and recorded as a
# region condition; outside it the route refuses with the reason (the integral diverges there), and positivity
# of the linear factors on the interval is required (no branch of a power is guessed).


def _powers_of_linear(f, x):
    """(C, [(L, r)], (lam, mu) or None): f = C prod L^r exp(lam x + mu) with L linear in x, else None."""
    C = api.number(1)
    lins = []
    ex = None
    for base, e in _mul_parts(f) if f.kind == "mul" else [(f, 1)]:
        if base.kind == "pow" and not depends(base.args[1], x):
            base, e = base.args[0], T(base.args[1] * e)
        if not depends(base, x):
            C = C * base ** e
            continue
        if base.kind == "call" and base.name == "exp" and not base.head.orders:
            arg = T(base.args[0] * e)
            cs = poly_coeffs(arg, x) if _rational_in(arg, x) else None
            if not cs or max(cs) != 1 or any(depends(v, x) for v in cs.values()) or ex is not None:
                return None
            ex = (cs[1], cs.get(0, api.number(0)))
            continue
        if not _rational_in(base, x):
            return None
        num, den = api.fraction(T(base))
        if depends(den, x):
            return None
        cs = poly_coeffs(num, x)
        if max(cs) != 1:
            return None
        lins.append((num, e, den))
    out = []
    for num, e, den in lins:
        C = C * den ** (-e)
        out.append((num, E(e)))
    # merge equal bases
    merged = []
    for L, e in out:
        for i, (L2, e2) in enumerate(merged):
            if T(L - L2) == 0:
                merged[i] = (L2, T(e + e2))
                break
        else:
            merged.append((L, e))
    return C, merged, ex


def _antideriv_check(F, f, x):
    params = _sample_params([f, F], [x])
    dF = api.diff(F, x)
    good = 0
    for pt in (api.rational(1, 3), api.rational(2, 5), api.rational(3, 7)):
        vals = {**params, x: pt}
        try:
            a = complex(api.evaluate(api.substitute(dF, vals), backend="arb", digits=30))
            b = complex(api.evaluate(api.substitute(f, vals), backend="arb", digits=30))
        except Exception:  # noqa: BLE001
            continue
        if abs(a - b) > 1e-15 * max(1.0, abs(b)):
            return False
        good += 1
    return good >= 2


def _binomial_power(f, x):
    """(C, alpha, A, B, beta, gamma) with f = C x^alpha (A + B x^beta)^gamma, else None."""
    C, alpha, P, gamma = api.number(1), api.number(0), None, None
    for base, e in (_mul_parts(f) if f.kind == "mul" else [(f, 1)]):
        if base.kind == "pow" and not depends(base.args[1], x):
            base, e = base.args[0], T(base.args[1] * e)
        e = E(e)
        if not depends(base, x):
            C = C * base ** e
        elif base == x:
            alpha = T(alpha + e)
        elif base.kind == "add" and P is None and len(base.args) == 2:
            P, gamma = base, e
        else:
            return None
    if P is None:
        return None
    t1, t2 = P.args
    if depends(t1, x):
        t1, t2 = t2, t1
    if depends(t1, x) or not depends(t2, x):
        return None
    # t2 = B x^beta
    Bc, beta = api.number(1), None
    for base, e in (_mul_parts(t2) if t2.kind == "mul" else [(t2, 1)]):
        if base.kind == "pow" and not depends(base.args[1], x):
            base, e = base.args[0], T(base.args[1] * e)
        if not depends(base, x):
            Bc = Bc * base ** e
        elif base == x and beta is None:
            beta = E(e)
        else:
            return None
    if beta is None or T(beta) == 0:
        return None
    return C, alpha, t1, Bc, beta, gamma


def _incomplete_beta(C, alpha, A, B, beta, gamma, x):
    if _is_int(gamma) and (_frac(gamma) >= 0 or (_is_int(alpha) and _is_int(beta))):
        return None                                      # a polynomial times a power, or rational: elementary
    s_ = T((alpha + 1) / beta)
    w = T(B / A)
    P = A + B * x ** beta
    norm = P ** gamma * (1 + w * x ** beta) ** (-gamma) if T(A - 1) != 0 else api.number(1)
    if T(alpha + 1) != 0:
        return C * x ** (alpha + 1) / (alpha + 1) * norm * api.hypergeometric2F1(-gamma, s_, s_ + 1, -w * x ** beta)
    if T(gamma + 1) == 0:
        return None
    # alpha = -1: int x^-1 P^gamma = (1/beta) int v^-1 (A + B v)^gamma dv
    v = 1 + w * x ** beta
    return C * (-(P ** (gamma + 1)) / (A * beta * (gamma + 1))) * api.hypergeometric2F1(1, gamma + 1, gamma + 2, v)


def integrate_hypergeometric(f, x):
    """An antiderivative of f in hypergeometric form (incomplete Beta and Euler-type integrands), verified by
    differentiation at sample points, or None."""
    f = E(f)
    try:
        cands = []
        bp = _binomial_power(f, x)
        if bp is not None:
            C, alpha, A, B, beta, gamma = bp
            if _elliptic_shape(alpha, beta, gamma):
                return None
            F = _incomplete_beta(C, alpha, A, B, beta, gamma, x)
            if F is not None:
                cands.append(F)
        pl = _powers_of_linear(f, x)
        if pl is not None and pl[2] is None and len(pl[1]) == 2:
            C, ((L1, r1), (L2, r2)), _ = pl
            q1, q2 = _frac(r1), _frac(r2)
            if q1 is not None and q2 is not None and q1.denominator <= 2 and q2.denominator <= 2:
                return None                      # R(x, sqrt(quadratic)): the algebraic route answers it
            for (La, ra), (Lb, rb) in (((L1, r1), (L2, r2)), ((L2, r2), (L1, r1))):
                ca, cb = poly_coeffs(La, x), poly_coeffs(Lb, x)
                a0, b0 = ca.get(0, api.number(0)), ca[1]
                u = _fresh("hgu", f)
                rest = T(cb.get(0, api.number(0)) - cb[1] * a0 / b0)
                if rest == 0:
                    continue
                G = _incomplete_beta(C / b0, ra, rest, T(cb[1] / b0), api.number(1), rb, u)
                if G is not None:
                    cands.append(api.substitute(G, {u: La}))
        from .._core import leaf_count
        cands.sort(key=leaf_count)
        for F in cands:
            F2 = _simplify_heads(F)
            for cand in ((F2, F) if F2 != F else (F,)):
                if _antideriv_check(cand, f, x):
                    return cand
    except (WolfSymbError, ArithmeticError, ZeroDivisionError, ValueError, TypeError, NotHypergeometric):
        return None
    return None


def _elliptic_shape(alpha, beta, gamma) -> bool:
    """x^alpha (A + B x^beta)^(j/2) with integer alpha and beta in 1..4: R(x, sqrt(P)) with deg P <= 4, which the
    algebraic route (algint: elementary and elliptic answers) handles."""
    g, b_, a_ = _frac(gamma), _frac(beta), _frac(alpha)
    return (g is not None and g.denominator == 2 and b_ in (1, 2, 3, 4)
            and a_ is not None and a_.denominator == 1)


# ---------------------------------------------------------------------------------------------- definite


def _route_refuse(reason):
    from ..definite import NotApplicable
    raise NotApplicable(reason)


def definite_route(prob):
    """Euler / Laplace / G&R 3.197-type integrals answered with 2F1, 1F1 or U (see the section comment);
    None when the integrand does not have that shape."""
    f, x, a, b = prob.f, prob.x, prob.a, prob.b
    from ..definite import isinf
    pl = _powers_of_linear(f, x)
    if pl is None:
        bp = _binomial_power(f, x)
        if bp is None:
            return None
        val = _binomial_definite(prob, bp, a, b)
        return None if val is None else pretty(val)
    C, lins, ex = pl
    if all(_is_int(r_) for _, r_ in lins):
        return None                              # polynomial / rational (times exp): elementary, other routes
    val = None
    if not isinf(a) and not isinf(b):
        val = _euler_finite(prob, C, lins, ex, E(a), E(b))
    elif not isinf(a) and isinf(b) and str(b) == "oo" and T(E(a)) == 0:
        val = _half_line(prob, C, lins, ex)
    return None if val is None else pretty(val)


def _binomial_definite(prob, bp, a, b):
    """int_a^b C x^alpha (A + B x^beta)^gamma for 0 <= a < b: the incomplete Beta antiderivative at the ends
    when its 2F1 argument stays off the cut [1, oo) on the interval (it is monotone in x); over (0, oo) the
    Beta function (G&R 3.241.4)."""
    from ..definite import isinf
    x = prob.x
    C, alpha, A, B, beta, gamma = bp
    if _sign(prob, A) <= 0 or _sign(prob, beta) <= 0:
        return None
    s_ = T((alpha + 1) / beta)
    if isinf(a):
        return None
    lo = E(a)
    if _sign(prob, lo) < 0:
        return None
    if lo == 0 and _sign(prob, s_) <= 0:
        _route_refuse(f"the integral diverges at 0 (Re((alpha + 1)/beta) = Re({api.to_text(s_)}) <= 0)")
    if isinf(b):
        if str(b) != "oo" or lo != 0 or _sign(prob, B) <= 0:
            return None
        if _sign(prob, -gamma - s_) <= 0:
            _route_refuse("the integral diverges at infinity (Re(-gamma - (alpha + 1)/beta) <= 0)")
        return (C * A ** gamma * T(B / A) ** (-s_) / beta * api.gamma(s_) * api.gamma(T(-gamma - s_))
                / api.gamma(T(-gamma)))
    hi = E(b)
    if _sign(prob, hi - lo) <= 0:
        return None
    w = T(-B / A)
    for end in (lo, hi):
        arg = T(w * end ** beta)
        if _sign(prob, 1 - arg) <= 0:
            return None                          # the 2F1 argument reaches its cut
    F = _incomplete_beta(C, alpha, A, B, beta, gamma, x)
    if F is None or T(alpha + 1) == 0:
        return None
    Fb = api.substitute(F, {x: hi})
    Fa = api.number(0) if lo == 0 else api.substitute(F, {x: lo})
    return _simplify_heads(T(Fb - Fa))


def _sign(prob, e):
    return prob.sign(T(e))


def _euler_finite(prob, C, lins, ex, lo, hi):
    x = prob.x
    if _sign(prob, hi - lo) <= 0:
        return None
    h = T(hi - lo)
    p = q = api.number(0)
    other = []
    pre = C
    for L, r in lins:
        cs = poly_coeffs(L, x)
        f1, e1 = cs[1], cs.get(0, api.number(0))
        root = T(-e1 / f1)
        if _eq(root, lo):
            if _sign(prob, f1) <= 0 and not _is_int(r):
                return None
            pre = pre * f1 ** r
            p = T(p + r)
        elif _eq(root, hi):
            if _sign(prob, -f1) <= 0 and not _is_int(r):
                return None
            pre = pre * (-f1) ** r
            q = T(q + r)
        else:
            other.append((L, r))
    if not other and ex is None and p == 0 and q == 0:
        return None
    for name, e in (("p", p), ("q", q)):
        if _sign(prob, e + 1) <= 0:
            _route_refuse(f"the Euler integral diverges at an endpoint: Re({name}) = Re({api.to_text(e)}) <= -1 "
                          "(outside the strip of convergence; the Beta/2F1 formula is not used)")
    beta_ = api.gamma(T(p + 1)) * api.gamma(T(q + 1)) / api.gamma(T(p + q + 2))
    scale = h ** T(p + q + 1)
    if len(other) > 1 or (other and ex is not None):
        return None
    if other:
        L, r = other[0]
        La, Lb = T(api.substitute(L, {x: lo})), T(api.substitute(L, {x: hi}))
        if _is_int(r):
            pass
        elif _sign(prob, La) <= 0 or _sign(prob, Lb) <= 0:
            return None                          # the linear factor changes sign or is negative on the interval
        z = T(1 - Lb / La)
        val = pre * scale * La ** r * beta_ * api.hypergeometric2F1(T(-r), T(p + 1), T(p + q + 2), z)
    elif ex is not None:
        lam, mu = ex
        val = (pre * scale * api.exp(T(lam * lo + mu)) * beta_
               * api.hypergeometric1F1(T(p + 1), T(p + q + 2), T(lam * h)))
    else:
        val = pre * scale * beta_
    return _simplify_heads(val)


def _half_line(prob, C, lins, ex):
    x = prob.x
    nu = api.number(1)                   # x^(nu - 1)
    facs = []
    pre = C
    for L, r in lins:
        cs = poly_coeffs(L, x)
        f1, e1 = cs[1], cs.get(0, api.number(0))
        if T(e1) == 0:
            if _sign(prob, f1) <= 0 and not _is_int(r):
                return None
            pre = pre * f1 ** r
            nu = T(nu + r)
            continue
        if _sign(prob, f1) <= 0 or _sign(prob, e1) <= 0:
            return None                      # (e + f x) must be positive on (0, oo)
        facs.append((T(e1 / f1), f1, r))
    if _sign(prob, nu) <= 0:
        _route_refuse(f"the integral diverges at 0: Re(nu) = Re({api.to_text(nu)}) <= 0 (the Beta/2F1 formula is not "
                      "used outside its strip)")
    if ex is not None:
        lam, mu = ex
        pz = T(-lam)
        if _sign(prob, pz) <= 0:
            _route_refuse("the Laplace-type integral needs Re(p) > 0 for exp(-p x)")
        if len(facs) == 0:
            return None
        if len(facs) != 1:
            return None
        beta, f1, r = facs[0]
        # int_0^oo x^(nu-1) exp(-p x) f1^r (beta + x)^r dx = f1^r beta^(nu + r) Gamma(nu) U(nu, nu + r + 1, p beta)
        val = (pre * api.exp(mu) * f1 ** r * beta ** T(nu + r) * api.gamma(nu)
               * api.hypergeometricU(nu, T(nu + r + 1), T(pz * beta)))
        return _simplify_heads(val)
    if len(facs) == 1:
        beta, f1, r = facs[0]
        mu_ = T(-r)
        if _sign(prob, mu_ - nu) <= 0:
            _route_refuse("the integral diverges at infinity (Re(mu - nu) <= 0)")
        return pre * f1 ** r * beta ** T(nu - mu_) * api.gamma(nu) * api.gamma(T(mu_ - nu)) / api.gamma(mu_)
    if len(facs) == 2:
        (b1, f1, r1), (b2, f2, r2) = facs
        mu_, rho = T(-r1), T(-r2)
        if _sign(prob, mu_ + rho - nu) <= 0:
            _route_refuse("the integral diverges at infinity (Re(mu + rho - nu) <= 0)")
        # G&R 3.197.1
        val = (pre * f1 ** r1 * f2 ** r2 * b1 ** (-mu_) * b2 ** T(nu - rho)
               * api.gamma(nu) * api.gamma(T(mu_ - nu + rho)) / api.gamma(T(mu_ + rho))
               * api.hypergeometric2F1(mu_, nu, T(mu_ + rho), T(1 - b2 / b1)))
        return _simplify_heads(val)
    return None
