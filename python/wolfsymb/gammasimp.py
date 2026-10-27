"""Gamma-function ratio, shift, reflection and duplication reduction (core plan C3 item 5, used by ``simplify``).

``gamma_simplify(expr)`` rewrites products and quotients of ``Gamma``, ``factorial``, ``binomial``, ``pochhammer`` and
``beta`` factors wherever they stand in an expression. Factors are collected by argument class: ``Gamma(S + c)``
and ``Gamma(S' + c')`` are in the same class when ``S = S'`` (the non-constant parts agree) and ``c - c'`` is an
integer (a rational integer, or a combination of symbols declared integer). Inside a class every factor is written
as a rational function times one reference ``Gamma``, with the reference chosen to give the smallest result:

* ``Gamma(x+n)/Gamma(x+m)`` for integer ``n - m`` is a product of linear factors; ``n!/(n-2)! = n (n-1)``;
* ``Gamma(x+n)/Gamma(x)`` with ``n`` a symbolic integer known to be nonnegative is ``pochhammer(x, n)`` (and the
  reciprocal for a nonpositive one);
* reflection ``Gamma(z) Gamma(1-z) = pi/sin(pi z)`` (also across a shift: ``Gamma(1/2+x) Gamma(1/2-x) = pi/cos(pi x)``);
* duplication ``Gamma(z) Gamma(z+1/2) = 2^(1-2z) sqrt(pi) Gamma(2z)``;
* ``beta(a, b)`` is expanded through Gamma when that cancels; ``Gamma(a) Gamma(b)/Gamma(a+b) -> beta(a, b)`` only with
  ``beta=True`` (the Gamma form is evaluable numerically, ``beta`` is not);
* in a sum, ``polygamma(m, x+n) = polygamma(m, x) + (-1)^m m! sum_k 1/(x+k)^(m+1)`` brings terms of one class to one
  reference.

Sums are handled by writing each Gamma-family term in Gamma normal form on one reference per argument class
(smallest integer shift) and cancelling, so ``pochhammer(1, n) - n!``, ``beta(a, b) - beta(b, a)`` and the Beta
contiguity relations collapse. Integer symbols are part of the class key (``Gamma(2n+1)/Gamma(2n-1)``).

Method: classes of arguments equal modulo Z with integer shifts, as in the term-ratio view of hypergeometric
terms (P. Paule and M. Schorn, "A Mathematica version of Zeilberger's algorithm for proving binomial coefficient
identities", J. Symbolic Comput. 20 (1995); the shift-equivalence of Gamma arguments is the first step of
Petkovsek, Wilf and Zeilberger, "A = B", 1996, ch. 5) and the design of SymPy's ``combsimp``/``gammasimp``
(ideas only, no code taken). Cost: linear in the number of Gamma factors plus one rational-function cancel.

All identities hold wherever the input is defined. Where an argument is a pole of the input the rational function
is the limit (a removable point); ``report=True`` lists those points.
"""

from __future__ import annotations

from fractions import Fraction
from math import factorial as _fact

from . import api

__all__ = ["gamma_simplify", "has_gamma_family", "SCRIPT_FUNCTIONS"]

_HEADS = frozenset(("Gamma", "factorial", "binomial", "pochhammer", "Pochhammer", "beta", "Beta", "polygamma"))
_MAX_FACTORS = 8       # shifts up to this many linear factors are written out, larger ones as pochhammer


def has_gamma_family(e) -> bool:
    return api._has_heads(e, _HEADS)


def _frac(e):
    try:
        return Fraction(e.to_python())
    except (TypeError, ValueError, AttributeError):
        return None


def _facts():
    from .assumptions import current_assumptions
    return current_assumptions()


def _is_int(e, facts) -> bool:
    q = _frac(e) if e.kind == "number" else None
    if q is not None:
        return q.denominator == 1
    try:
        return facts.ask(api.function("element", 2)(e, api.symbol("integers"))) is True
    except Exception:  # noqa: BLE001
        return False


# ------------------------------------------------------------------------------------------ arguments

def _split(arg, facts):
    """(S, f, shift): arg = S + f + shift with S the non-constant part, f in [0, 1) rational and shift an integer
    (a rational integer plus integer-symbol terms) as an Expr."""
    terms = list(arg.args) if arg.kind == "add" else [arg]
    rest, c, ints = [], Fraction(0), []
    for t in terms:
        q = _frac(t) if t.kind == "number" else None
        if q is not None:
            c += q
        elif t.kind == "symbol" and _is_int(t, facts):
            ints.append(t)
        elif t.kind == "mul" and len(t.args) == 2 and t.args[0].kind == "number" and _frac(t.args[0]) is not None \
                and _frac(t.args[0]).denominator == 1 and t.args[1].kind == "symbol" and _is_int(t.args[1], facts):
            ints.append(t)
        else:
            rest.append(t)
    k = c.numerator // c.denominator
    f = c - k
    if not rest and ints:
        # an argument made only of integer symbols and rationals: the symbols stay in S, so that Gamma(2n+1) and
        # Gamma(2n-1) share a class and their ratio is a polynomial
        return api.add(*ints), f, api.number(k)
    S = api.add(*rest) if len(rest) > 1 else rest[0] if rest else api.number(0)
    shift = api.add(api.number(k), *ints) if ints else api.number(k)
    return S, f, shift


def _poch(z, n):
    return api.function("pochhammer", 2)(z, n)


def _ratio(z, D, facts):
    """Gamma(z + D) / Gamma(z) for an integer D (a number or integer symbols) as an Expr, or None."""
    if D.kind == "number":
        k = int(_frac(D))
        if k == 0:
            return api.number(1)
        if k > 0:
            return api.mul(*[z + i for i in range(k)]) if k <= _MAX_FACTORS else _poch(z, api.number(k))
        m = -k
        den = api.mul(*[z - i for i in range(1, m + 1)]) if m <= _MAX_FACTORS else _poch(z - m, api.number(m))
        return 1 / den
    try:
        if facts.ask(api.ge(D, 0)) is True:
            return _poch(z, D)
        if facts.ask(api.le(D, 0)) is True:
            return 1 / _poch(z + D, -D)
    except Exception:  # noqa: BLE001
        pass
    return None


def _sin_pi(S, w):
    """sin(pi (S + w)) for rational w, reduced to sin(pi S), cos(pi S) or sin(pi (S + w')) with 0 <= w' < 1."""
    n = w.numerator // w.denominator
    w2 = w - n
    sign = -1 if n % 2 else 1
    if w2 == 0:
        return sign * api.sin(api.pi * S)
    if w2 == Fraction(1, 2):
        return sign * api.cos(api.pi * S)
    return sign * api.sin(api.pi * (S + api.rational(w2.numerator, w2.denominator)))


# ------------------------------------------------------------------------------------------ products

def _is_gamma(b):
    return b.kind == "call" and b.name in _HEADS and b.name != "polygamma"


def _gamma_units(b, k, facts):
    """[(arg, exponent)] of the Gamma form of factor b^k, or None."""
    n = b.name
    a = b.args
    if n == "Gamma" and len(a) == 1:
        return [(a[0], k)]
    if n == "factorial" and len(a) == 1:
        return [(a[0] + 1, k)]
    if n in ("pochhammer", "Pochhammer") and len(a) == 2:
        return [(a[0] + a[1], k), (a[0], -k)]
    if n in ("beta", "Beta") and len(a) == 2:
        return [(a[0], k), (a[1], k), (a[0] + a[1], -k)]
    if n == "binomial" and len(a) == 2:
        return [(a[0] + 1, k), (a[1] + 1, -k), (a[0] - a[1] + 1, -k)]
    return None


def _numeric_gamma(arg, k):
    """Exact rational value of Gamma(arg)^k for a positive integer arg (None otherwise)."""
    q = _frac(arg) if arg.kind == "number" else None
    if q is not None and q.denominator == 1 and 1 <= q <= 170:
        return Fraction(_fact(int(q) - 1)) ** k
    return None


def _reduce_units(units, facts):
    """(rational Expr, [(arg, exp)], forced): the reduced form of a product of Gamma factors."""
    rat = api.number(1)
    forced = False
    cur = list(units)
    for _ in range(4):
        # constants first
        keep = []
        for arg, k in cur:
            v = _numeric_gamma(arg, k)
            if v is not None:
                rat = rat * api.rational(v.numerator, v.denominator)
            else:
                keep.append((arg, k))
        classes = {}
        for arg, k in keep:
            S, f, shift = _split(arg, facts)
            classes.setdefault((S, f), []).append((shift, k, arg))
        residual, changed = [], False
        for key, items in classes.items():
            S, f = key
            merged = {}
            for shift, k, arg in items:
                merged[shift] = merged.get(shift, 0) + k
            if len(merged) == 1:
                (shift, k), = merged.items()
                residual.append((S + api.rational(f.numerator, f.denominator) + shift, k))
                continue
            best = None
            for ref in merged:
                z = S + api.rational(f.numerator, f.denominator) + ref
                r, ok = api.number(1), True
                for shift, k in merged.items():
                    if shift == ref:
                        continue
                    D = api.expand(shift - ref)
                    t = _ratio(z, D, facts)
                    if t is None:
                        ok = False
                        break
                    r = r * (t if k == 1 else t ** api.number(k))
                if not ok:
                    continue
                M = sum(merged.values())
                score = api.leaf_count(r) + (0 if M == 0 else 3)
                if best is None or score < best[0]:
                    best = (score, r, z, M)
            if best is None:
                residual.extend((a, k) for _, k, a in items)
            else:
                _, r, z, M = best
                rat = rat * r
                changed = True
                if M != 0:
                    residual.append((z, M))
        # reflection and duplication on the residual list
        residual, extra, acted = _pair_rules(residual, facts)
        rat = rat * extra
        forced = forced or acted
        cur = residual
        if not (changed or acted):
            break
    return rat, cur, forced


def _pair_rules(res, facts):
    """Apply reflection and duplication to pairs of residual (arg, exp); returns (list, factor, acted)."""
    res = [list(p) for p in res]
    factor, acted = api.number(1), False
    again = True
    while again:
        again = False
        for i in range(len(res)):
            for j in range(len(res)):
                if i == j or res[i][1] == 0 or res[j][1] == 0:
                    continue
                ai, mi = res[i]
                aj, mj = res[j]
                if mi * mj <= 0:
                    continue
                Si, fi, _ = _split(ai, facts)
                Sj, fj, _ = _split(aj, facts)
                if Si == 0 or Sj == 0 or _int_only(Si, facts) or _int_only(Sj, facts):
                    continue
                p = min(abs(mi), abs(mj)) * (1 if mi > 0 else -1)
                # reflection: Gamma(z) Gamma(1 - z)
                if i < j and api.expand(Si + Sj) == 0 and (fi + fj).denominator == 1:
                    k = api.expand(aj + ai - 1)
                    t = _ratio(1 - ai, k, facts) if k.kind == "number" or _is_int(k, facts) else None
                    if t is not None:
                        S, w = _wsplit(ai, facts)
                        refl = api.pi / (_sin_pi(S, w) if w is not None else api.sin(api.pi * ai))
                        factor = factor * (refl * t) ** api.number(p)
                        res[i][1] -= p
                        res[j][1] -= p
                        acted, again = True, True
                        break
                # duplication: Gamma(z) Gamma(z + 1/2)
                if Si == Sj and (fj - fi) % 1 == Fraction(1, 2) and fi < fj + (0 if fj > fi else 1):
                    k = api.expand(aj - ai - api.rational(1, 2))
                    if k.kind == "number" or _is_int(k, facts):
                        t = _ratio(ai + api.rational(1, 2), k, facts)
                        if t is not None and (fi < Fraction(1, 2) or fj < fi):
                            z2 = api.expand(2 * ai)
                            dup = api.number(2) ** api.expand(p * (1 - z2)) * api.sqrt(api.pi) ** api.number(p)
                            factor = factor * dup * t ** api.number(p)
                            res[i][1] -= p
                            res[j][1] -= p
                            res.append([z2, p])
                            acted, again = True, True
                            break
            if again:
                break
        res = [r for r in res if r[1] != 0]
    return [tuple(r) for r in res], factor, acted


def _int_only(S, facts) -> bool:
    """S is built from integer symbols only (reflection and duplication are not written for those)."""
    syms = api.free_symbols(S)
    return bool(syms) and all(_is_int(t, facts) for t in syms)


def _wsplit(arg, facts):
    """(S, w) with arg = S + w, w a rational constant (None when integer symbols are present)."""
    S, f, shift = _split(arg, facts)
    if shift.kind != "number":
        return None, None
    return S, f + _frac(shift)


def _beta_collect(res):
    """Gamma(a)^p Gamma(b)^p / Gamma(a+b)^p -> beta(a, b)^p on the residual list."""
    res = [list(p) for p in res]
    made = []
    for ci in range(len(res)):
        ac, mc = res[ci]
        if mc >= 0:
            continue
        for i in range(len(res)):
            for j in range(i, len(res)):
                if i == ci or j == ci:
                    continue
                if res[i][1] <= 0 or res[j][1] <= 0 or res[ci][1] >= 0:
                    continue
                if api.expand(res[i][0] + res[j][0] - ac) != 0:
                    continue
                if i == j:
                    q = min(res[i][1] // 2, -res[ci][1])
                else:
                    q = min(res[i][1], res[j][1], -res[ci][1])
                if q <= 0:
                    continue
                made.append((res[i][0], res[j][0], q))
                res[i][1] -= q * (2 if i == j else 1)
                if i != j:
                    res[j][1] -= q
                res[ci][1] += q
    return [tuple(r) for r in res if r[1] != 0], made


def _reduce_mul(m, facts, beta=False, force=False):
    """The reduced product for a mul node, or m itself. ``force`` returns the Gamma normal form even when it is
    larger (used to compare the terms of a sum) and also accepts a single factor."""
    units, rest = [], []
    for a in (m.args if m.kind == "mul" else [m]):
        b, k = a, 1
        if a.kind == "pow" and a.args[1].kind == "number" and _frac(a.args[1]) is not None \
                and _frac(a.args[1]).denominator == 1:
            b, k = a.args[0], int(_frac(a.args[1]))
        u = _gamma_units(b, k, facts) if _is_gamma(b) else None
        if u is None:
            rest.append(a)
        else:
            units.extend(u)
    if len(units) < (1 if force else 2):
        return m
    for arg, _ in units:
        q = _frac(arg) if arg.kind == "number" else None
        if q is not None and q.denominator == 1 and q <= 0:
            return m                       # a pole: leave to the kernel
    rat, residual, forced = _reduce_units(units, facts)
    residual, made = _beta_collect(residual) if beta else (residual, [])
    parts = rest + [rat]
    for arg, k in residual:
        g = api.gamma(arg)
        parts.append(g if k == 1 else g ** api.number(k))
    for a, b, q in made:
        bt = api.function("beta", 2)(a, b)
        parts.append(bt if q == 1 else bt ** api.number(q))
    new = api.mul(*parts)
    # tidy the rational part
    try:
        c = api.cancel(new) if not residual and not made and not any(p.kind == "call" for p in rest) else new
        if api.leaf_count(c) < api.leaf_count(new):
            new = c
    except Exception:  # noqa: BLE001
        pass
    if force or forced or not residual and not made or api.leaf_count(new) < api.leaf_count(m):
        return new
    return m


# ------------------------------------------------------------------------------------------ polygamma

def _poly_term(t):
    """(coefficient, m, arg) of c * polygamma(m, arg) with a numeric order, or None."""
    if t.kind == "call" and t.name == "polygamma":
        c, p = api.number(1), t
    elif t.kind == "mul":
        ps = [a for a in t.args if a.kind == "call" and a.name == "polygamma"]
        if len(ps) != 1:
            return None
        p = ps[0]
        c = api.mul(*[a for a in t.args if a is not p]) if len(t.args) > 2 else [a for a in t.args if a is not p][0]
    else:
        return None
    m = _frac(p.args[0]) if p.args[0].kind == "number" else None
    if m is None or m.denominator != 1 or m < 0:
        return None
    return c, int(m), p.args[1]


def _count_poly(e) -> int:
    if e.kind == "call" and e.name == "polygamma":
        return 1
    return sum(_count_poly(t) for t in e.args) if e.kind in ("add", "mul", "pow", "call") and e.args else 0


def _gamma_factor(b):
    """(arg, k) when b is Gamma(arg)^k with a rational integer k, else None."""
    k = 1
    if b.kind == "pow" and b.args[1].kind == "number" and _frac(b.args[1]) is not None \
            and _frac(b.args[1]).denominator == 1:
        b, k = b.args[0], int(_frac(b.args[1]))
    if b.kind == "call" and b.name == "Gamma" and len(b.args) == 1:
        return b.args[0], k
    return None


def _unify_references(terms, facts):
    """Rewrite the Gamma factors of all terms of a sum onto one reference per argument class (the smallest
    integer shift), so that terms that differ by Gamma shifts become comparable."""
    shifts, parsed = {}, []
    for t in terms:
        fs = []
        for a in (t.args if t.kind == "mul" else [t]):
            g = _gamma_factor(a)
            if g is None:
                fs.append((a, None))
                continue
            S, f, shift = _split(g[0], facts)
            fs.append((a, (S, f, shift, g[1])))
            if S != 0 and shift.kind == "number":
                key = (S, f)
                q = int(_frac(shift))
                shifts[key] = min(shifts.get(key, q), q)
        parsed.append(fs)
    out = []
    for t, fs in zip(terms, parsed):
        parts, changed = [], False
        for a, info in fs:
            if info is None or info[0] == 0 or info[2].kind != "number":
                parts.append(a)
                continue
            S, f, shift, k = info
            ref = shifts[(S, f)]
            z = S + api.rational(f.numerator, f.denominator) + ref
            D = api.number(int(_frac(shift)) - ref)
            r = _ratio(z, D, facts)
            if r is None:
                parts.append(a)
                continue
            changed = changed or D != 0
            g = api.gamma(z)
            parts.append((r * g) ** api.number(k) if k != 1 else r * g)
        out.append(api.mul(*parts) if changed else t)
    return out


def _normalise_sum(a, facts):
    """Write every Gamma-family term in its Gamma normal form; keep that when the sum then collapses
    (``pochhammer(1, n) - n!``, ``beta(a, b) - beta(b, a)``, ``beta(a+1, b) + beta(a, b+1) - beta(a, b)``)."""
    terms = []
    for t in a.args:
        if (t.kind == "mul" or _is_gamma(t)) and has_gamma_family(t):
            try:
                t = _reduce_mul(t, facts, False, True)
            except Exception:  # noqa: BLE001
                pass
        terms.append(t)
    if all(p is q for p, q in zip(terms, a.args)):
        return a
    terms = _unify_references(terms, facts)
    new = api.add(*terms)
    try:
        c = api.cancel(new)
        if api.leaf_count(c) < api.leaf_count(new):
            new = c
    except Exception:  # noqa: BLE001
        pass
    return new if api.leaf_count(new) < api.leaf_count(a) else a


def _reduce_add(a, facts):
    a = _normalise_sum(a, facts)
    if a.kind != "add":
        return a
    groups, info = {}, {}
    for idx, t in enumerate(a.args):
        pt = _poly_term(t)
        if pt is None:
            continue
        c, m, arg = pt
        S, f, shift = _split(arg, facts)
        if S == 0 or shift.kind != "number":
            continue
        groups.setdefault((m, S, f), []).append((idx, c, int(_frac(shift)), arg))
    if not any(len({s for _, _, s, _ in v}) > 1 for v in groups.values()):
        return a
    repl = {}
    for (m, S, f), items in groups.items():
        shifts = {s for _, _, s, _ in items}
        if len(shifts) < 2:
            continue
        ref = min(shifts)
        z = S + api.rational(f.numerator, f.denominator) + ref
        for idx, c, s, arg in items:
            D = s - ref
            if D > 12:
                break
            corr = api.add(*[1 / (z + i) ** (m + 1) for i in range(D)]) if D else api.number(0)
            corr = corr * ((-1) ** m * _fact(m))
            repl[idx] = c * (api.function("polygamma", 2)(api.number(m), z) + corr)
        else:
            continue
    if not repl:
        return a
    new = api.add(*[repl.get(i, t) for i, t in enumerate(a.args)])
    new = api.expand(new) if api.leaf_count(api.expand(new)) <= api.leaf_count(new) else new
    return new if (_count_poly(new) < _count_poly(a) or api.leaf_count(new) < api.leaf_count(a)) else a


# ------------------------------------------------------------------------------------------ driver

def _gamma_pass(e, facts, beta=False):
    memo = {}

    def go(x):
        if x in memo:
            return memo[x]
        out = x
        if x.kind in ("add", "mul", "pow", "call") and x.args:
            args = [go(a) for a in x.args]
            if any(p is not q for p, q in zip(args, x.args)):
                out = api.rebuild(x, args)
            if out.kind == "mul" or (out.kind == "call" and out.name in ("beta", "Beta", "binomial", "pochhammer",
                                                                          "Pochhammer", "factorial")):
                out = _reduce_mul(out, facts, beta)
            elif out.kind == "add":
                out = _reduce_add(out, facts)
        memo[x] = out
        return out

    return go(e)


def _poles(e, facts):
    """Strings naming the argument values at which a Gamma factor of the input has a pole."""
    out, seen, stack = [], set(), [e]
    while stack:
        x = stack.pop()
        if x in seen:
            continue
        seen.add(x)
        if x.kind == "call" and x.name in _HEADS:
            args = {"Gamma": x.args[:1], "factorial": [x.args[0] + 1], "pochhammer": x.args[:1], "Pochhammer": x.args[:1],
                    "beta": x.args, "Beta": x.args, "polygamma": x.args[1:], "binomial": [x.args[0] + 1]}.get(x.name, [])
            for a in args:
                if a.kind != "number" and not (a.kind == "number"):
                    out.append(f"{api.to_text(a)} not in {{0, -1, -2, ...}}")
        if x.kind in ("add", "mul", "pow", "call"):
            stack.extend(x.args)
    return sorted(set(out))


def gamma_simplify(expr, report: bool = False, facts=None, beta: bool = False):
    """Reduce ratios and products of Gamma-type factors (see the module docstring).

    ``beta=True`` also folds ``Gamma(a)Gamma(b)/Gamma(a+b)`` into ``beta(a, b)`` (off by default: ``beta`` has no
    numerical evaluator, the Gamma form has).

    ``report=True`` returns ``{"value", "conditions", "removable"}``: ``conditions`` are the argument values at
    which a Gamma factor of the input has a pole, and ``removable`` says that where the reduced form is finite
    it is the limit of the input there (the input itself is undefined at those points).

    >>> from wolfsymb import parse
    >>> gamma_simplify(parse("Gamma(x+1)/Gamma(x)"))
    x
    """
    e = api._as_expr(expr)
    if not has_gamma_family(e):
        return {"value": e, "conditions": [], "removable": False} if report else e
    facts = facts if facts is not None else _facts()
    value = _gamma_pass(e, facts, beta)
    if not report:
        return value
    return {"value": value, "conditions": _poles(e, facts) if value != e else [], "removable": value != e}


SCRIPT_FUNCTIONS = {"gammaSimplify": lambda e: gamma_simplify(e)}
