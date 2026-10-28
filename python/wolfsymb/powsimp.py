"""Merging of powers and logarithms (core plan C3, canonical radicals and powers), used by ``simplify``.

``powsimp(expr, facts=None)`` rewrites, wherever they stand in an expression:

* ``a^n b^n -> (a b)^n`` for factors with the same exponent whose bases are positive, except that one base may
  be arbitrary (positive constants such as
  ``1/2`` and ``1 + sqrt(5)``, or symbols proved positive by the assumptions): ``(1/2)^n (1+sqrt(5))^n``
  becomes ``((1+sqrt(5))/2)^n`` and ``sqrt(x) sqrt(y)`` becomes ``sqrt(x y)`` for ``x, y > 0``;
* sums of logarithms of positive rationals through the prime factorisation of the arguments:
  ``log(2) + log(3) - log(6) -> 0``, ``log(6) - log(2) -> log(3)``;
* ``log(a) + log(b) - log(c) -> log(a b / c)`` for positive ``a, b, c`` and integer coefficients.

A rewrite is kept only when the leaf count does not grow (ties go to the merged form for powers). ``x^a x^b``
is already one power ``x^(a+b)`` in the kernel, and products of numeric radicals with equal exponents
(``sqrt(2) sqrt(3) = sqrt(6)``) are merged at evaluation time (``cpp/expr/build.cpp``).

All identities are exact on the stated domains; nothing here is applied to a base that is not provably positive.
"""

from __future__ import annotations

from fractions import Fraction

from . import api
from . import simppipe as _pipe
from .simprules import F_HALF_OF_POW, F_MUL_HALF_POW, F_MUL_TWO_POWS, F_POW_BASE_MUL, ask, profile  # per-call memos

__all__ = ["powsimp", "power_simplify", "has_powsimp_candidates", "SCRIPT_FUNCTIONS"]


def _frac(e):
    try:
        v = e.to_python()
        return Fraction(v) if not isinstance(v, complex) else None
    except (TypeError, ValueError, AttributeError):
        return None


def _facts():
    from .assumptions import current_assumptions
    return current_assumptions()


class _Positive:
    """Memoised positivity test: constants numerically (certified), the rest through the assumptions."""

    def __init__(self, facts):
        self.facts = facts
        self.memo: dict = {}

    def __call__(self, a) -> bool:
        r = self.memo.get(a)
        if r is None:
            r = self.memo[a] = self._test(a)
        return r

    def _test(self, a) -> bool:
        if a.kind == "number":
            q = _frac(a)
            return q is not None and q > 0
        try:
            if not api.free_symbols(a):
                b = api.evaluate(a, backend="arb", digits=30)
                return bool(b.certified and b._im == 0 and b._re > 4 * b.radius and b._re > 0)
            if self.facts is not None:
                return ask(self.facts, api.gt(a, 0)) is True
        except Exception:  # noqa: BLE001
            return False
        return False


def has_powsimp_candidates(e) -> bool:
    """True when some node of e can be changed by powsimp: a logarithm, a product of at least two powers or with a root
    (power with denominator 2), a square root of a power or of a product with a power, or a power of a product.  The tests are
    necessary conditions of the node rewrites (_spread_base, _sqrt_abs, _merge_product, _absorb, the log merges), so an
    expression for which this is False is returned untouched, and the bottom-up pass cannot start elsewhere."""
    prof = profile(e)      # the same tests from the per-call node profile
    if prof is not None:
        return "log" in prof[0] or bool(prof[1] & (F_MUL_TWO_POWS | F_MUL_HALF_POW | F_POW_BASE_MUL | F_HALF_OF_POW))
    stack, seen = [e], set()
    while stack:
        x = stack.pop()
        if x in seen:
            continue
        seen.add(x)
        k = x.kind
        if k == "call":
            if x.head.name == "log":
                return True
            stack.extend(x.args)
        elif k == "mul":
            pows = [a for a in x.args if a.kind == "pow"]
            if len(pows) >= 2:
                return True
            for a in pows:
                q = _frac(a.args[1])
                if q is not None and q.denominator == 2:
                    return True
            stack.extend(x.args)
        elif k == "pow":
            base, ex = x.args
            if base.kind == "mul":
                return True                   # _spread_base (any exponent) and _sqrt_abs
            if base.kind == "pow" and _frac(ex) == Fraction(1, 2):
                return True                   # sqrt(u^n)
            stack.extend(x.args)
        elif k == "add":
            stack.extend(x.args)
    return False


def _split_power(f):
    if f.kind == "pow":
        return f.args[0], f.args[1]
    return f, None


def _distribute(base):
    """c*(a + b) with a rational c > 0 as the sum c a + c b: the kernel would split c^n off (c (a+b))^n."""
    if base.kind == "mul":
        nums = [a for a in base.args if a.kind == "number"]
        rest = [a for a in base.args if a.kind != "number"]
        if len(nums) == 1 and len(rest) == 1 and rest[0].kind == "add":
            return api.expand(base)
    return base


def _expanded(base):
    """The expansion of a product of sums (constants or polynomials), or the base itself."""
    if base.kind == "mul" and sum(1 for a in base.args if a.kind == "add") >= 1:
        try:
            return api.expand(base)
        except Exception:  # noqa: BLE001
            return base
    return base


def _spread_base(node):
    """(-(a + b)/2)^n as (-a/2 - b/2)^n: one sum under the power, when the kernel keeps it and it is not larger."""
    b = node.args[0]
    if b.kind != "mul":
        return node
    nb = _distribute(b)
    if nb is b or nb == b:
        return node
    out = nb ** node.args[1]
    return out if out.kind == "pow" and api.leaf_count(out) <= api.leaf_count(node) else node


def _is_real(f, facts) -> bool:
    if f.kind == "number":
        return _frac(f) is not None
    try:
        return ask(facts, api.function("element", 2)(f, api.symbol("reals"))) is True
    except Exception:  # noqa: BLE001
        return False


def _sqrt_abs(node, facts):
    """sqrt(x^2 y^2 r) -> abs(x) abs(y) sqrt(r) for real x, y (even powers of real factors leave the root as abs)."""
    if node.kind != "pow" or _frac(node.args[1]) != Fraction(1, 2):
        return node
    base = node.args[0]
    parts = list(base.args) if base.kind == "mul" else [base]
    out, rest = [], []
    for f in parts:
        b, m = _split_power(f)
        mv = _frac(m) if m is not None else None
        if mv is not None and mv.denominator == 1 and mv > 0 and mv % 2 == 0 and b.kind != "number" and _is_real(b, facts):
            out.append(api.modulus(b) ** api.number(int(mv) // 2))
        else:
            rest.append(f)
    if not out:
        return node
    new = api.mul(*out) * (api.sqrt(api.mul(*rest)) if rest else api.number(1))
    return new if api.leaf_count(new) < api.leaf_count(node) else node


def _absorb(node, positive, facts):
    """f^k u^e -> (f^(k/e) u)^e for a positive factor f and a square-root-type power u^e (e = p/2): g sqrt(1 - 1/g^2)
    becomes sqrt(g^2 - 1) and (1+b)/sqrt(1-b^2) becomes sqrt((1+b)/(1-b)); kept only when strictly smaller."""
    for _ in range(3):
        if node.kind != "mul":
            return node
        args = list(node.args)
        done = False
        for i, fi in enumerate(args):
            b, k = _split_power(fi)
            kv = Fraction(1) if k is None else _frac(k)
            if fi.kind == "number" or kv is None or kv.denominator != 1 or kv == 0 or not positive(b) or b.kind == "number":
                continue
            for j, fj in enumerate(args):
                if j == i or fj.kind != "pow":
                    continue
                ev = _frac(fj.args[1])
                if ev is None or ev.denominator != 2:
                    continue
                m = kv / ev
                if m.denominator != 1:
                    continue
                try:
                    nb = api.cancel(api.together(b ** api.number(int(m)) * fj.args[0]))
                except Exception:  # noqa: BLE001
                    continue
                new = nb ** fj.args[1]
                if api.leaf_count(new) < api.leaf_count(api.mul(fi, fj)):
                    args = [a for t, a in enumerate(args) if t not in (i, j)] + [new]
                    node = api.mul(*args)
                    done = True
                    break
            if done:
                break
        if not done:
            return node
    return node


def _merge_product(node, positive, strict=False):
    groups: dict = {}
    for i, f in enumerate(node.args):
        b, ex = _split_power(f)
        if ex is None:
            continue
        groups.setdefault(ex, []).append(i)
    # b^(-e) with b > 0 joins the group of exponent e as (1/b)^e: sqrt(a)/sqrt(b) = sqrt(a/b) (b > 0 fixes the branch)
    inverted: dict = {}
    for ex in list(groups):
        q = _frac(ex)
        if q is not None and q < 0 and q.denominator != 1 and -ex in groups:
            moved = [i for i in groups[ex] if positive(node.args[i].args[0])]
            if moved:
                groups[-ex] = groups[-ex] + moved
                groups[ex] = [i for i in groups[ex] if i not in moved]
                inverted.update((i, node.args[i].args[0] ** -1) for i in moved)
    used: set = set()
    new_factors = []
    for ex, idx in groups.items():
        good = [i for i in idx if i in inverted or positive(node.args[i].args[0])]
        rest = [i for i in idx if i not in good]
        if good and len(rest) == 1:     # a > 0: a^n b^n = (a b)^n for any b and n (arg(a b) = arg b)
            good = good + rest
        if len(good) < 2:
            continue
        base = inverted.get(good[0], node.args[good[0]].args[0])
        for i in good[1:]:
            base = base * inverted.get(i, node.args[i].args[0])
        group = api.mul(*[node.args[i] for i in good])
        cost = api.leaf_count(group)
        best = None
        quotient = any(i in inverted for i in good)
        # a quotient is merged only when it cancels (sqrt(c^2 - v^2)/sqrt(1 - v^2/c^2) = sqrt(c^2)), never to the
        # same-size sqrt(x/y)
        candidates = (_distribute(base), _expanded(base))
        if quotient:
            b2 = api.cancel(api.together(base))
            parts = [api.leaf_count(node.args[i].args[0]) for i in good]
            candidates = (b2,) if api.leaf_count(b2) < max(parts) else ()
        for b2 in candidates:     # the product itself, or its expansion (sqrt(2+r2) sqrt(2-r2))
            f = b2 ** ex
            c = api.leaf_count(f)
            # a single power may tie (compared as a group: the surrounding product only changes its factor count);
            # anything else (the kernel split it again, or it evaluated) must be strictly smaller
            ok = c < cost - 1 if quotient else c < cost if (f.kind != "pow" or strict) else c <= cost
            if ok and (best is None or c < best[0]):
                best = (c, f)
        if best is None:
            continue
        f = best[1]
        used.update(good)
        new_factors.append(f)
    if not used:
        return node
    return api.mul(*([a for i, a in enumerate(node.args) if i not in used] + new_factors))


def _primes(n: int) -> dict:
    out, p = {}, 2
    while p * p <= n:
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        p += 1 if p == 2 else 2
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def _log_term(t):
    """(coefficient, argument) of c*log(a), or None."""
    if t.kind == "call" and t.head.name == "log" and len(t.args) == 1:
        return Fraction(1), t.args[0]
    if t.kind == "mul" and len(t.args) == 2 and t.args[0].kind == "number":
        c, g = _frac(t.args[0]), t.args[1]
        if c is not None and g.kind == "call" and g.head.name == "log" and len(g.args) == 1:
            return c, g.args[0]
    return None


def _num(q: Fraction):
    return api.number(q) if q.denominator == 1 else api.number(q.numerator) / api.number(q.denominator)


_MAX_LOG_POWER_BITS = 65536    # keep in step with kMaxLogPowerBits (cpp/simplify/powsimp.cpp)


def _log_power_small(pairs) -> bool:
    """True when prod p**c (integer c) has at most _MAX_LOG_POWER_BITS bits: a leaf count counts log(2**(2**31)) as
    smaller than 2**31 log(2), and that integer is 256 MB (fuzz f11_1231)."""
    bits = 0
    for p, c in pairs:
        bits += abs(int(c)) * (int(p).bit_length() + 1)
        if bits > _MAX_LOG_POWER_BITS:
            return False
    return True


def _merge_logs(node, positive):
    terms = list(node.args)
    info = [_log_term(t) for t in terms]
    # logarithms of positive rationals: prime vector
    rat = [i for i, v in enumerate(info) if v is not None and v[1].kind == "number" and _frac(v[1]) is not None
           and _frac(v[1]) > 0]
    best = node
    if rat:
        vec: dict = {}
        for i in rat:
            c, q = info[i][0], _frac(info[i][1])
            for p, k in _primes(q.numerator).items():
                vec[p] = vec.get(p, 0) + c * k
            for p, k in _primes(q.denominator).items():
                vec[p] = vec.get(p, 0) - c * k
        vec = {p: c for p, c in vec.items() if c != 0}
        others = [t for i, t in enumerate(terms) if i not in set(rat)]
        cands = [[_num(c) * api.log(api.number(p)) for p, c in sorted(vec.items())]]
        all_int = all(c.denominator == 1 for c in vec.values())
        if vec and all_int and _log_power_small(vec.items()):
            q = Fraction(1)
            for p, c in vec.items():
                q *= Fraction(p) ** int(c)
            cands.append([api.log(_num(q))])
        elif vec and not all_int:
            from math import gcd
            den = 1
            for c in vec.values():
                den = den * c.denominator // gcd(den, c.denominator)
            g = Fraction(1, den)
            ints = {p: c / g for p, c in vec.items()}
            from functools import reduce
            gg = reduce(gcd, [int(c) for c in ints.values()])
            if gg:
                g, ints = g * gg, {p: c / gg for p, c in ints.items()}
            if gg and _log_power_small(ints.items()):
                q = Fraction(1)
                for p, c in ints.items():
                    q *= Fraction(p) ** int(c)
                cands.append([_num(g) * api.log(_num(q))])
        base_cost = api.leaf_count(api.add(*[terms[i] for i in rat]))
        pick = min(cands, key=lambda c: api.leaf_count(api.add(*c)) if c else 0)
        if not vec or api.leaf_count(api.add(*pick)) < base_cost or (len(pick) < len(rat)):
            terms = others + pick
            info = [_log_term(t) for t in terms]
    # logarithms of positive symbolic or constant quantities with integer coefficients
    sym = [i for i, v in enumerate(info) if v is not None and v[0].denominator == 1 and positive(v[1])
           and v[1].kind != "number"]
    if len(sym) >= 2:
        arg = None
        for i in sym:
            c, a = info[i]
            f = a ** api.number(int(c))
            arg = f if arg is None else arg * f
        terms = [t for i, t in enumerate(terms) if i not in set(sym)] + [api.log(arg)]
    out = api.add(*terms) if terms else api.number(0)
    if out == node:
        return node
    return out if api.leaf_count(out) <= api.leaf_count(node) else node


def _fold_log_powers(e):
    """log(4) -> 2 log(2) when log(2) or another log(2^k) occurs too, so that log combinations can cancel."""
    seen_logs, stack, done = {}, [e], set()
    while stack:
        x = stack.pop()
        if x in done:
            continue
        done.add(x)
        if x.kind == "call" and x.head.name == "log" and len(x.args) == 1 and x.args[0].kind == "number":
            q = _frac(x.args[0])
            if q is not None and q > 1 and q.denominator == 1:
                pr = _primes(q.numerator)
                if len(pr) == 1:
                    (p, k), = pr.items()
                    seen_logs.setdefault(p, {})[k] = x
        if x.kind in ("add", "mul", "pow", "call"):
            stack.extend(x.args)
    mapping = {}
    from math import gcd
    from functools import reduce
    for p, ks in seen_logs.items():
        if len(ks) < 2:
            continue
        g = reduce(gcd, ks)
        for k, node in ks.items():
            if k != g:
                mapping[node] = api.number(k // g) * api.log(api.number(p ** g))
    for old, new in mapping.items():
        e = api.replace(e, old, new)
    return e


def powsimp(expr, facts=None, *, powers: bool = True, logs: bool = True, strict: bool = False):
    """``expr`` with products of equal-exponent powers and sums of logarithms merged (see the module docstring).

    ``facts`` is an ``Assumptions`` (default: the ambient assumptions); ``powers=False`` or ``logs=False`` switch
    one family off; ``strict=True`` (the pre-search call of ``simplify``) accepts a merge only when the group
    gets strictly smaller, so factors that may still cancel against others are not fused."""
    e = api._as_expr(expr)
    if _pipe.active():          # the same passes in C++ (cpp/simplify/powsimp.cpp, wave 10)
        return _pipe.powsimp(e, facts if facts is not None else _facts(), powers, logs, strict)
    if not has_powsimp_candidates(e):
        return e
    if logs:
        e = _fold_log_powers(e)
    facts_obj = facts if facts is not None else _facts()
    positive = _Positive(facts_obj)
    memo: dict = {}

    def go(x):
        r = memo.get(x)
        if r is not None:
            return r
        if x.kind in ("add", "mul", "pow", "call") and x.args:
            args = [go(a) for a in x.args]
            y = api.rebuild(x, args) if any(a is not b and a != b for a, b in zip(args, x.args)) else x
        else:
            y = x
        if y.kind == "pow" and powers:
            y = _sqrt_abs(_spread_base(y), facts_obj)
        elif y.kind == "mul" and powers:
            y = _absorb(_merge_product(y, positive, strict), positive, facts_obj)
        elif y.kind == "add" and logs:
            y = _merge_logs(y, positive)
        memo[x] = y
        return y

    return go(e)


def power_simplify(expr, assumptions=None, *, powers: bool = True, logs: bool = True):
    """Merge ``a^n b^n`` and sums of logarithms whose bases are positive (constants, or proved by ``assumptions``).

    Public entry point of ``wolfsymb.powsimp.powsimp``; ``assumptions`` is anything ``Assumptions`` accepts."""
    from .assumptions import Assumptions, current_assumptions
    facts = Assumptions(current_assumptions(), assumptions) if assumptions is not None else None
    return powsimp(expr, facts, powers=powers, logs=logs)


SCRIPT_FUNCTIONS = {"powerSimplify": lambda e, *a: power_simplify(e, list(a) if a else None)}
