"""Sums over the roots of a polynomial: the rootSum head (integration plan P4).

>>> x, t = symbols("x t")
>>> root_sum(t**2 + 1, 1/(x - t), t)
2 * x / (x^2 + 1)

``rootSum(p, form, t)`` is the sum of ``form`` over the roots ``t`` of the polynomial ``p``, counted with
multiplicity (Mathematica ``RootSum[Function[t, p], Function[t, form]]``); ``t`` is bound (not a free symbol,
not replaced by ``substitute``). It appears in antiderivatives of rational functions whose logarithmic part
has no compact form in radicals (``integrate(1/(x**3 + x + 1), x)``).
"""

from __future__ import annotations

from . import _core
from ._core import Expr
from .api import _as_expr

__all__ = ["root_sum", "root_sum_explicit"]


def root_sum(p, form, t) -> Expr:
    """The sum of form over the roots t of the polynomial p (with multiplicity); t is bound.

    A form that is a rational function of t (and at most one other symbol) with rational coefficients is
    summed exactly at once (reduction modulo p and Newton's power sums), as are forms free of t
    (deg(p) form) and linear p. Otherwise ``rootSum(p, form, t)`` stays: its numerical value sums form over
    all complex roots (FLINT/Arb), its derivative in x is ``rootSum(p, d form/dx, t)`` (moving roots when p
    depends on x), and :func:`root_sum_explicit` writes it with radicals where that is compact."""
    t = _as_expr(t)
    ctx = t.context
    return _core.builtin_function("rootSum", ctx, 3)(_as_expr(p, ctx), _as_expr(form, ctx), t)


def root_sum_explicit(expr, max_leaves: int = 600) -> Expr:
    """expr with each rootSum replaced by explicit terms where possible: factors of p over Q of degree 1 by
    their root; a form c(t) log(S(t, x)) by Rioboo's real form (logarithms of real polynomials and arctangents
    of polynomials, continuous on the real line) when the roots have radicals (degree <= 2, pure cubics,
    quartics that split over a real quadratic or biquadratic field) and the result has at most max_leaves
    leaves. The real form of the log part equals the rootSum up to a locally constant function (it is an
    equally valid antiderivative); other terms are equal."""
    return _core.root_sum_explicit(_as_expr(expr), max_leaves)


# ---------------------------------------------------------------------------------------------- roots on circles

from fractions import Fraction as _Fraction


def _coeffs(p, t):
    from .api import coefficients, expand
    try:
        cs = coefficients(expand(p), t)
        return {k: _Fraction(str(v)) for k, v in cs.items()}
    except (ValueError, Exception):  # noqa: BLE001 - not a polynomial with rational coefficients
        return None


def _circle_roots(p, t):
    """(rho, [q_k]) with the roots of p equal to rho exp(I pi q_k) (q_k rational in [0, 2)): binomials
    a t^n + b and cyclotomic polynomials Phi_m(t); else None."""
    from math import gcd
    from .api import rational
    cs = _coeffs(p, t)
    if cs is None:
        return None
    cs = {k: v for k, v in cs.items() if v != 0}
    n = max(cs)
    if n < 2:
        return None
    if set(cs) == {0, n}:
        w = -cs[0] / cs[n]
        rho = rational(abs(w.numerator), w.denominator) ** rational(1, n)
        off = 0 if w > 0 else 1
        return rho, [_Fraction(2 * k + off, n) % 2 for k in range(n)]
    lc = cs[n]
    if any((v / lc).denominator != 1 for v in cs.values()):
        return None
    mono = [int(cs.get(k, 0) / lc) for k in range(n + 1)]
    from .trig import _cyclotomic_coeffs
    for m in range(3, 2 * n * n + 3):
        phi = _cyclotomic_coeffs(m)
        if len(phi) - 1 == n and list(phi) == mono:
            return rational(1), [_Fraction(2 * k, m) for k in range(m) if gcd(k, m) == 1]
    return None


def _poly_mod_inverse(A, B, P):
    """A/B modulo P (Fraction coefficient lists, low degree first) as a list of length deg P, or None."""
    def trim(a):
        a = list(a)
        while a and a[-1] == 0:
            a.pop()
        return a

    def sub(a, b):
        n = max(len(a), len(b))
        return trim([(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(n)])

    def mul(a, b):
        if not a or not b:
            return []
        out = [_Fraction(0)] * (len(a) + len(b) - 1)
        for i, u in enumerate(a):
            for j, v in enumerate(b):
                out[i + j] += u * v
        return trim(out)

    def divmod_(a, b):
        a = trim(a)
        q = [_Fraction(0)] * max(1, len(a) - len(b) + 1)
        while len(a) >= len(b) and a:
            c = a[-1] / b[-1]
            k = len(a) - len(b)
            q[k] = c
            a = sub(a, [0] * k + [c * v for v in b])
        return trim(q), a
    r0, r1 = trim(P), trim(divmod_(B, P)[1])
    s0, s1 = [], [_Fraction(1)]
    while r1:
        q, r = divmod_(r0, r1)
        r0, r1 = r1, r
        s0, s1 = s1, sub(s0, mul(q, s1))
    if len(r0) != 1:
        return None
    inv = [c / r0[0] for c in s0]
    res = divmod_(mul(trim(A), inv), P)[1]
    return res + [_Fraction(0)] * (len(P) - 1 - len(res))


def _trig_pi(name, r):
    """cos(pi r) or sin(pi r) with the angle reduced to [0, pi/4] (cos and sin swapped, signs out)."""
    from .api import cos, pi, rational, sin
    r = r % 2
    sign = 1
    if name == "sin":
        if r > 1:
            r, sign = r - 1, -sign
        if r > _Fraction(1, 2):
            r = 1 - r
        if r > _Fraction(1, 4):
            name, r = "cos", _Fraction(1, 2) - r
    else:
        if r > 1:
            r = 2 - r
        if r > _Fraction(1, 2):
            r, sign = 1 - r, -sign
        if r > _Fraction(1, 4):
            name, r = "sin", _Fraction(1, 2) - r
    f = cos if name == "cos" else sin
    return sign * f(rational(r.numerator, r.denominator) * pi)


def circle_form(rs, x):
    """rootSum(p, c(t) log(x - t), t) for p a binomial or a cyclotomic polynomial (roots rho exp(I pi q)) in
    real form: real roots give c(r) log(x - r), conjugate pairs Re c log(x^2 - 2 rho cos(pi q) x + rho^2)
    - 2 Im c atan((x - rho cos(pi q))/(rho sin(pi q))) (continuous on the real line), with the constants
    cos(pi q), sin(pi q) (radicals where the kernel folds them: denominators 1, 2, 3, 4, 6). None otherwise."""
    from .api import atan, expand, fraction, free_symbols, log, number, together
    p, form, t = rs.args
    found = _circle_roots(p, t)
    if found is None:
        return None
    rho, qs = found
    # form = c(t) log(x - t)
    fs = form.args if form.kind == "mul" else [form]
    logs = [f for f in fs if f.kind == "call" and f.name == "log"]
    if len(logs) != 1 or expand(logs[0].args[0] - (x - t)) != 0:
        return None
    c = together(form / logs[0])
    if x in free_symbols(c):
        return None
    A, B = fraction(c)
    ca, cb, cp = _coeffs(A, t), _coeffs(B, t), _coeffs(p, t)
    if ca is None or cb is None or cp is None:
        return None
    lst = lambda d: [d.get(k, _Fraction(0)) for k in range(max(d) + 1)]
    C = _poly_mod_inverse(lst(ca), lst(cb), lst(cp))
    if C is None:
        return None
    from .api import rational
    out = number(0)
    for q in qs:
        if q == 0 or q == 1:                                    # a real root +-rho
            r = rho if q == 0 else -rho
            cr = sum((rational(v.numerator, v.denominator) * r ** j for j, v in enumerate(C) if v), number(0))
            out = out + cr * log(x - r)
            continue
        if q > 1:
            continue                                            # the lower conjugate, paired with 2 - q
        re_c = sum((rational(v.numerator, v.denominator) * rho ** j * _trig_pi("cos", j * q)
                    for j, v in enumerate(C) if v), number(0))
        im_c = sum((rational(v.numerator, v.denominator) * rho ** j * _trig_pi("sin", j * q)
                    for j, v in enumerate(C) if v), number(0))
        a, b = rho * _trig_pi("cos", q), rho * _trig_pi("sin", q)
        out = out + re_c * log(x ** 2 - 2 * a * x + rho ** 2) - 2 * im_c * atan((x - a) / b)
    return out


def _pole_form(rs, x):
    """rootSum(R, c(t) log S(t, x), t) written over its poles, rootSum(d, a(z)/d'(z) log(x - z), z) with a/d its
    derivative (a rational function: rational forms are summed exactly)."""
    from .api import diff, fraction, free_symbols, log, substitute, together
    t = rs.args[2]
    g = together(diff(rs, x))
    if "rootSum" in str(g):
        return rs
    a, d = fraction(g)
    if t in free_symbols(a) or t in free_symbols(d):
        return rs
    return root_sum(substitute(d, {x: t}), substitute(a, {x: t}) / substitute(diff(d, x), {x: t}) * log(x - t), t)


def explicit_circles(F, x, max_leaves: int = 600):
    """F with each rootSum over a binomial or cyclotomic polynomial (log(x - t) forms) written in real form
    (circle_form) when that has at most max_leaves leaves."""
    from . import _core
    from .api import number
    terms = F.args if F.kind == "add" else [F]
    out = number(0)
    changed = False
    for term in terms:
        fs = term.args if term.kind == "mul" else [term]
        rs = [f for f in fs if f.kind == "call" and f.name == "rootSum"]
        if len(rs) == 1:
            try:
                E = circle_form(rs[0], x)
                if E is None:
                    E = circle_form(_pole_form(rs[0], x), x)
            except Exception:  # noqa: BLE001
                E = None
            if E is not None and _core.leaf_count(E) <= max_leaves:
                out = out + term / rs[0] * E
                changed = True
                continue
        out = out + term
    return out if changed else F
