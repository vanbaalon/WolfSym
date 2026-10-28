"""Rewrites that let the limit engines decide sequence-type limits at +oo (core plan wave 7, W7-1).

Two rewrites, tried by ``gruntz.gruntz_limit`` when the kernel engine and Gruntz's algorithm answer Unknown:

* **Dominant exponential.** A sum whose terms include several exponentials c_i B_i^(a_i x) with different growth
  rates a_i log B_i (2^n + 3^n, 4^n + 3^n + n^5) is written M (1 + R) with M the fastest term and R made of
  exponentials with negative rates and of polynomial terms times 1/M. The kernel limit engine needs this form
  because its comparability test does not relate 2^n to 3^n (irrational ratio of the exponents). Powers and logs of
  such a sum are split (log S = log c_M + a_M x log B_M + log(1 + R); S^e = c_M^e B_M^(a_M x e) (1 + R)^e), so
  (2^n + 3^n)^(1/n) -> 3. Same idea as the factoring step of Gruntz's MRV rewriting (D. Gruntz, PhD thesis, ETH
  Zurich 1996, sect. 3), done before the engine sees the sum.
* **Stirling.** gamma(a x + b), factorial, binomial and pochhammer with arguments linear in x are replaced by
  Stirling's series sqrt(2 pi) z^(z - 1/2) e^(-z) (1 + 1/(12 z) + 1/(288 z^2) - 139/(51840 z^3) - ...) (Stirling
  1730; coefficients: Abramowitz and Stegun 6.1.37; Nemes, "On the coefficients of the asymptotic expansion of n!",
  J. Integer Seq. 13, 2010) truncated after K terms. The limit is accepted only when the truncations K = 4 and
  K = 7 give the same exact value, so a limit that depends on the neglected terms (n^3 (gamma(n + 1)/(stirling) - 1))
  is left Unknown rather than guessed.

A wrong value is never returned from a step that is not justified: anything outside the patterns above returns None.
"""
from __future__ import annotations

from fractions import Fraction

from . import api as _api
from .api import Expr

_STIRLING = [Fraction(1), Fraction(1, 12), Fraction(1, 288), Fraction(-139, 51840), Fraction(-571, 2488320),
             Fraction(163879, 209018880), Fraction(5246819, 75246796800), Fraction(-534703531, 902961561600)]

_ACTIVE = [False]


def _core():
    return _api._core


def _dep(e, x):
    return _core().depends_on(e, x)


def _rat(e):
    if isinstance(e, Expr) and e.kind == "number":
        try:
            v = e.to_python()
        except TypeError:
            return None
        if isinstance(v, (int, Fraction)):
            return Fraction(v)
    return None


def _walk(e, fn):
    if e.kind in ("number", "symbol", "constant"):
        return fn(e)
    new = [_walk(a, fn) for a in e.args]
    if not all(a is b or a == b for a, b in zip(e.args, new)):
        e = _core().rebuild(e, new)
    return fn(e)


def _linear(h, x):
    """(a, b) with h = a x + b, a a nonzero rational and b free of x; else None."""
    if not _dep(h, x):
        return None
    try:
        d = _api.coefficients(_api.expand(h), [x])
    except Exception:  # noqa: BLE001
        return None
    if set(d) - {(0,), (1,)} or (1,) not in d:
        return None
    a = _rat(d[(1,)])
    if a is None or a == 0:
        return None
    b = d.get((0,), _api.number(0))
    return a, b


# ------------------------------------------------------------------------------------ dominant exponential

def _exp_term(t, x):
    """(coefficient, base, slope a, shift) of c B^(a x + b) with B a positive rational and a rational; else None."""
    coef, pw = _api.number(1), None
    for g in (t.args if t.kind == "mul" else [t]):
        if g.kind == "pow" and _dep(g.args[1], x) and not _dep(g.args[0], x):
            if pw is not None:
                return None
            pw = g
        elif not _dep(g, x):
            coef = coef * g
        else:
            return None
    if pw is None:
        return None
    B = _rat(pw.args[0])
    lin = _linear(pw.args[1], x)
    if B is None or B <= 0 or B == 1 or lin is None:
        return None
    a, b = lin
    cq = _rat(coef)
    if cq is None or cq <= 0:
        return None
    return cq, B, a, b


def _rate(B, a):
    import math
    return float(a) * math.log(float(B))


def _split_sum(S, x):
    """For a sum S with at least two terms growing exponentially: (M, R) with S = M (1 + R), M the fastest term as
    (coefficient, rate expression) and R the rest divided by M; else None."""
    if S.kind != "add":
        return None
    info = []
    for t in S.args:
        e = _exp_term(t, x)
        if e is not None:
            info.append((t, e))
    if len(info) < 1:
        return None
    rates = sorted(((_rate(B, a), t, (c, B, a, b)) for t, (c, B, a, b) in info), key=lambda r: -r[0])
    top = rates[0]
    if top[0] <= 1e-9:
        return None
    if len(rates) > 1 and abs(rates[0][0] - rates[1][0]) < 1e-9:
        return None            # equal growth: leave the sum to the engine
    # the other terms must be polynomially bounded or exponentials: anything else (gamma, x^x, ...) is not handled
    for t in S.args:
        if t is top[1] or t == top[1]:
            continue
        if _exp_term(t, x) is None and _dep(t, x):
            for n in _core().function_names(t):
                if n not in ("log", "exp", "sin", "cos", "sqrt"):
                    return None
            if any(g.kind == "pow" and _dep(g.args[1], x) for g in _subterms(t)):
                return None
    c, B, a, b = top[2]
    Mt = top[1]
    R = sum((t / Mt for t in S.args if not (t is Mt or t == Mt)), _api.number(0))
    return Mt, (c, B, a, b), R


def _finite_limit(e, x):
    if not _dep(e, x):
        return True
    v = _api.limit(e, x, _api.oo)
    return isinstance(v, Expr) and v is not _api.oo and v is not _api._minus_oo and "Unknown" not in str(v) \
        and not _api.free_symbols(v) - set()


def _tends_to_zero(R, x):
    """Every term of R tends to 0 (each decided separately by the engine: no comparison between them is needed)."""
    for t in (R.args if R.kind == "add" else [R]):
        v = _api.limit(t, x, _api.oo)
        if not (isinstance(v, Expr) and v.kind == "number" and _rat(v) == 0):
            return False
    return True


def _subterms(e):
    yield e
    if e.kind not in ("number", "symbol", "constant"):
        for a in e.args:
            yield from _subterms(a)


def dominant_exponential(expr, x):
    """expr with every sum of exponentials split as M (1 + R) in power and log contexts; None when nothing applies."""
    changed = [False]

    def fn(n):
        if n.kind == "pow" and _dep(n.args[0], x):
            sp = _split_sum(n.args[0], x)
            if sp is not None:
                Mt, (c, B, a, b), R = sp
                e = n.args[1]
                changed[0] = True
                if _tends_to_zero(R, x) and _finite_limit(e, x):
                    return Mt ** e                         # (1 + R)^e -> 1 for R -> 0 and e -> a finite value
                return Mt ** e * (1 + R) ** e            # S^e = M^e (1 + R)^e (M > 0)
        if n.kind == "call" and n.name == "log" and _dep(n.args[0], x):
            sp = _split_sum(n.args[0], x)
            if sp is not None:
                Mt, _, R = sp
                changed[0] = True
                return _api.log(Mt) + _api.log(1 + R)
        return n
    out = _walk(expr, fn)
    return out if changed[0] else None


# ------------------------------------------------------------------------------------ Stirling

_POSITIVE: set = set()      # series factors 1 + 1/(12 z) + ... of Stirling rewrites (> 0 for large z)


def _stirling(z, K):
    s = _api.sqrt(2 * _api.pi) * _api.exp((z - _api.rational(1, 2)) * _api.log(z) - z)
    ser = _api.number(1)
    for k in range(1, K + 1):
        g = _STIRLING[k]
        ser = ser + _api.rational(g.numerator, g.denominator) / z ** k
    _POSITIVE.add(ser)
    return s * ser


def _positive(f, x):
    """f > 0 for large x, known structurally: exp(...), positive numbers/constants, the Stirling series factors, x,
    sqrt/powers of such."""
    if f.kind == "number":
        q = _rat(f)
        return q is not None and q > 0
    if f.kind == "constant":
        return str(f) in ("pi", "e")
    if f == x or f in _POSITIVE:
        return True
    if f.kind == "call" and f.name == "exp":
        # exp(h) > 0 needs a real h: exp(x log(-x))^(1/x) is not exp(log(-x)) (W7-6)
        from .gruntz import is_eventually_real
        return is_eventually_real(f.args[0], x, positive=_POSITIVE)
    if f.kind == "mul":
        return all(_positive(a, x) for a in f.args)
    if f.kind == "pow":
        return _positive(f.args[0], x)
    return False


def _pow_split(base, e, x):
    """base^e for a base known to be positive, as a product of exp(h e) and powers of the factors; None otherwise.
    Avoids the kernel limit engine's handling of exp(h)^(1/x) with h ~ x log x, which loses the cancellation of
    n log(n + 1) against n log n."""
    if base.kind == "call" and base.name == "exp":
        return _api.exp(base.args[0] * e)
    if base.kind == "mul" and all(_positive(a, x) for a in base.args):
        parts = [_pow_split(a, e, x) for a in base.args]
        return _api.number(1) * _mulall([p if p is not None else a ** e for p, a in zip(parts, base.args)])
    if base.kind == "pow" and _positive(base.args[0], x):
        inner = _pow_split(base.args[0], base.args[1] * e, x)
        return inner if inner is not None else base.args[0] ** (base.args[1] * e)
    return None


def _mulall(fs):
    out = _api.number(1)
    for f in fs:
        out = out * f
    return out


def _normalise_powers(expr, x):
    def fn(n):
        if n.kind == "pow" and _dep(n.args[1], x) and _positive(n.args[0], x) and n.args[0].kind != "symbol":
            r = _pow_split(n.args[0], n.args[1], x)
            if r is not None:
                return r
        return n
    return _walk(expr, fn)


def stirling_rewrite(expr, x, K):
    """gamma/factorial/binomial/pochhammer with arguments linear in x (positive slope) replaced by Stirling's series
    with K correction terms; None when nothing applies or an argument is not of that form."""
    changed = [False]
    bad = [False]

    def G(z):
        if _linear(z, x) is None or _linear(z, x)[0] <= 0:
            if _dep(z, x):
                bad[0] = True
            return _api.gamma(z)
        changed[0] = True
        return _stirling(z, K)

    def fn(n):
        if n.kind != "call":
            return n
        # Euler's Gamma is the built-in head `Gamma` (parse reads gamma(...) as Gamma(...)); a user function must
        # carry another name and stays opaque (limit(f(n + 1)^(1/n)/n) is Unknown). factorial, binomial and pochhammer are
        # the system's names for the Gamma family (as in gammasimp).
        if n.name == "Gamma" and n.head.is_builtin and len(n.args) == 1 and _dep(n.args[0], x):
            return G(n.args[0])
        if n.name == "factorial" and len(n.args) == 1 and _dep(n.args[0], x):
            return G(n.args[0] + 1)
        if n.name == "pochhammer" and len(n.args) == 2 and (_dep(n.args[0], x) or _dep(n.args[1], x)):
            a, m = n.args
            return G(a + m) / G(a)
        if n.name == "binomial" and len(n.args) == 2 and (_dep(n.args[0], x) or _dep(n.args[1], x)):
            p, q = n.args
            return G(p + 1) / (G(q + 1) * G(p - q + 1))
        return n
    out = _walk(expr, fn)
    if bad[0] or not changed[0]:
        return None
    return out


# ------------------------------------------------------------------------------------ entry

def rewrite_limit(expr, x):
    """The limit at +oo of expr through the rewrites above, or None."""
    if _ACTIVE[0]:
        return None
    _ACTIVE[0] = True
    try:
        for build in (_dominant, _stirling_both):
            try:
                v = build(expr, x)
            except Exception:  # noqa: BLE001
                v = None
            if v is not None:
                return v
        return None
    finally:
        _ACTIVE[0] = False


def _decided(v):
    return v is not None and not (hasattr(v, "__class__") and v.__class__.__name__ == "_UnknownType")


def _dominant(expr, x):
    new = dominant_exponential(expr, x)
    if new is None:
        return None
    new = _normalise_powers(new, x)
    v = _api.limit(new, x, _api.oo)
    return v if _decided(v) and _sane(v, new, x) else None


def _sane(v, e, x):
    """The value agrees with e evaluated at large x (a guard against a wrong answer from the kernel engine): a finite
    value within 1e-3 (relative) at x = 10^6 and 10^5 with the error not growing; +-oo: |e| > 100 and growing."""
    import mpmath
    try:
        from .definite import mpcallable            # mpmath evaluation without an exact substitution first (huge powers)
        f = mpcallable(e, x)
        vals = []
        with mpmath.workdps(40):
            for pt in (10 ** 5, 10 ** 6):
                vals.append(complex(f(mpmath.mpf(pt))))
        if v is _api.oo or v is _api._minus_oo:
            sgn = 1 if v is _api.oo else -1
            return all(sgn * z.real > 100 for z in vals) and sgn * vals[1].real > sgn * vals[0].real
        if not isinstance(v, Expr):
            return False
        b = _api.evaluate(v, backend="arb", digits=30)
        L = complex(float(b.real), float(b.imag))
        tol = 1e-3 * max(1.0, abs(L))
        return abs(vals[1] - L) < tol and abs(vals[1] - L) <= abs(vals[0] - L) + 1e-12
    except Exception:  # noqa: BLE001
        return False


def _stirling_both(expr, x):
    a = stirling_rewrite(expr, x, 4)
    if a is None:
        return None
    b = stirling_rewrite(expr, x, 7)
    a, b = _normalise_powers(a, x), _normalise_powers(b, x)
    va = _api.limit(a, x, _api.oo)
    if not _decided(va):
        return None
    vb = _api.limit(b, x, _api.oo)
    if not _decided(vb):
        return None
    if (va is vb or (isinstance(va, Expr) and isinstance(vb, Expr) and _api.equivalent(va, vb) is True)) \
            and _sane(va, b, x):
        return va
    return None
