"""Contiguous relations as a normal form: Bessel J, Y, I, K in the order, Hurwitz zeta and polygamma in the argument.

Calls of one family that differ by integer shifts (``besselJ(n - 1, x)``, ``besselJ(n + 1, x)``) are expressed through
two basis functions by the three-term recurrences (DLMF 10.6.1, 10.29.1) and put over a common denominator; the
result is kept when it has fewer leaves than the input. This proves the classical identities
(``J_{n-1} + J_{n+1} = 2n J_n / x`` and its I, K, Y forms) and any consequence of them, with no assumption: the
recurrences hold for every complex order and argument. The shifts of ``hurwitzZeta(s, x + k)`` (DLMF 25.11.3) and
``polygamma(m, x + k)`` (DLMF 5.15.1) are handled the same way with a single basis function.

References: Abramowitz-Stegun 9.1.27, 9.6.26; DLMF 10.6.1, 10.29.1, 25.11.3, 5.15.1. The reduction to a two-term
basis is the standard normal form for holonomic three-term recurrences (Zeilberger, "A holonomic systems approach to
special functions identities", 1990).
"""

from __future__ import annotations

from fractions import Fraction

from . import api

__all__ = ["contiguous_simplify"]

_BESSEL = ("besselJ", "besselY", "besselI", "besselK")
_HEADS = _BESSEL + ("hurwitzZeta", "polygamma")
_MAX_SHIFT = 8
_UID = [0]


def _calls(e):
    """{(head, key): [call, ...]} of the calls with at least one companion; key is the argument that stays fixed."""
    found: dict = {}
    stack, seen = [e], set()
    while stack:
        x = stack.pop()
        if x in seen:
            continue
        seen.add(x)
        if x.kind == "call" and x.name in _HEADS and len(x.args) == 2:
            fixed = x.args[1] if x.name in _BESSEL else x.args[0]
            found.setdefault((x.name, fixed), []).append(x)
        if x.args:
            stack.extend(x.args)
    return found


def _integer(d):
    d = api.expand(d)
    if d.kind != "number":
        return None
    try:
        q = Fraction(d.to_python())
    except (TypeError, ValueError):
        return None
    return int(q) if q.denominator == 1 else None


def _varying(c):
    return c.args[0] if c.name in _BESSEL else c.args[1]


def _classes(calls):
    """Split calls into classes whose varying arguments differ by integers: [[(shift, call), ...], ...]."""
    out: list = []
    for c in calls:
        v = _varying(c)
        for cls in out:
            k = _integer(v - _varying(cls[0][1]))
            if k is not None:
                cls.append((k, c))
                break
        else:
            out.append([(0, c)])
    return out


def _bessel_basis(head, v0, x, kmax, f0, f1):
    """f_k for k = 0..kmax as expressions in the basis f0 = F_{v0}, f1 = F_{v0+1}."""
    fs = [f0, f1]
    for k in range(2, kmax + 1):
        c = 2 * (v0 + (k - 1)) / x
        a, b = fs[k - 1], fs[k - 2]
        fs.append(c * a - b if head in ("besselJ", "besselY") else (b - c * a if head == "besselI" else b + c * a))
    return fs


def _other_basis(head, fixed, x0, kmax, f0):
    fs = [f0]
    for j in range(kmax):
        if head == "hurwitzZeta":
            fs.append(fs[-1] - (x0 + j) ** (-fixed))
        else:
            m = int(fixed.to_python())
            sign = -1 if m % 2 else 1
            fs.append(fs[-1] + sign * api.number(_fact(m)) * (x0 + j) ** (-(m + 1)))
    return fs


def _fact(m):
    from math import factorial
    return factorial(m)


def _reduce_class(head, fixed, cls, repl):
    """Fill ``repl`` {call: expression in basis symbols} for one class; returns {symbol: call} for the basis."""
    lo = min(k for k, _ in cls)
    hi = max(k for k, _ in cls)
    if hi == lo or hi - lo > _MAX_SHIFT:
        return None
    base = next(c for k, c in cls if k == lo)
    v0 = _varying(base)
    _UID[0] += 1
    s0 = api.symbol(f"contigBasis{_UID[0]}a")
    s1 = api.symbol(f"contigBasis{_UID[0]}b")
    if head in _BESSEL:
        fs = _bessel_basis(head, v0, fixed, hi - lo, s0, s1)
        calls = {s0: base, s1: api.function(head, 2)(v0 + 1, fixed)}
    else:
        fs = _other_basis(head, fixed, v0, hi - lo, s0)
        calls = {s0: base}
    for k, c in cls:
        repl[c] = fs[k - lo]
    return calls


def _map(e, table, memo):
    """``e`` with the subtrees in ``table`` replaced (``api.substitute`` replaces symbols only)."""
    got = table.get(e)
    if got is not None:
        return got
    if not e.args:
        return e
    done = memo.get(e)
    if done is None:
        done = memo[e] = api.rebuild(e, [_map(a, table, memo) for a in e.args])
    return done


def contiguous_simplify(expr):
    """``expr`` with Bessel, Hurwitz and polygamma calls that differ by integer shifts reduced to a basis, when that
    shortens it; else ``expr`` itself."""
    e = api._as_expr(expr)
    found = _calls(e)
    repl: dict = {}
    back: dict = {}
    for (head, fixed), calls in found.items():
        if len(set(calls)) < 2:
            continue
        for cls in _classes(list(dict.fromkeys(calls))):
            if len(cls) < 2:
                continue
            got = _reduce_class(head, fixed, cls, repl)
            if got:
                back.update(got)
    if not repl:
        return e
    try:
        new = api.together(_map(e, repl, {}))
        new = _map(new, back, {})
    except Exception:           # noqa: BLE001  (budget exceeded or a pole: leave the input alone)
        return e
    return new if api.leaf_count(new) < api.leaf_count(e) else e
