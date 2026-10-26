"""Special cases of the hypergeometric heads (HG-03): closed forms with checked preconditions.

``simplify(expr)`` rewrites every hypergeometric head of ``expr`` (bottom-up) for which a rule applies:

- cancellation of an upper parameter against an equal lower one (not when the common value is a non-positive
  integer: there the series is a truncated one, not the shorter function);
- terminating series (an upper parameter -n, n <= ``max_degree``) as polynomials, also when a lower
  parameter -m with m >= n would be a pole of the infinite series (Mathematica's convention);
- elementary closed forms: 0F0 = exp, 1F0 = (1 - z)^(-a), 2F1(1, 1; 2; z) = -log(1 - z)/z,
  2F1(1/2, 1; 3/2; z) (atan / atanh), 2F1(1/2, 1/2; 3/2; z) (asin / asinh), 1F1(1; 2; z) = (exp(z) - 1)/z;
- Bessel functions: 0F1(; b; z) through J_{b-1} or I_{b-1}, 1F1(a; 2a; z) through I_{a-1/2},
  U(a, 2a, z) through K_{a-1/2}; U(a, a + 1, z) = z^(-a); U(1/2, 1/2, z) = sqrt(pi) exp(z) erfc(sqrt(z));
- error functions and the incomplete gamma function: 1F1(1/2; 3/2; z) (erf / erfi), 1F1(a; a + 1; z) through
  E_{1-a} (Mathematica's Gamma(a, z) = z^a E_{1-a}(z));
- complete elliptic integrals in the parameter m (Mathematica's convention, not the modulus k):
  2F1(1/2, 1/2; 1; m) = 2 K(m)/pi, 2F1(-1/2, 1/2; 1; m) = 2 E(m)/pi;
- special values: Gauss's sum at z = 1 (only when Re(c - a - b) > 0 is decided), Kummer's theorem at z = -1
  (c = 1 + a - b), Gauss's second theorem and Bailey's theorem at z = 1/2.

Every rule states its precondition and is applied only when the precondition is decided on the exact
parameters (a rule never guesses a sign); regularized heads use the ordinary closed form divided by
prod Gamma(b_j) only where no lower parameter is a pole. The identities hold on the principal branches
(cuts as Mathematica), including on the cuts; tests/unit/test_hypergeom_special.py checks each numerically.
"""

from __future__ import annotations

from fractions import Fraction

from .. import api

__all__ = ["simplify", "describe", "RULES", "legendre_to_hyper"]

_FIXED = {
    "hypergeometric0F1": (0, False), "hypergeometric0F1Regularized": (0, True),
    "hypergeometric1F1": (1, False), "hypergeometric1F1Regularized": (1, True),
    "hypergeometric2F1": (2, False), "hypergeometric2F1Regularized": (2, True),
}

# rule name -> statement (shown by hyper_simplify(..., explain=True) and in the reference)
RULES = {
    "cancel": "pFq(a, c; b, c; z) = (p-1)F(q-1)(a; b; z) for c not a non-positive integer",
    "regularizedShift": "pFq~ with lower poles -m_j: z^K prod (a)_K / (K! prod Gamma(b+K)) (p+1)F(q+1)(a+K, 1; b+K, K+1; z), K = max m_j + 1",
    "terminating": "an upper parameter -n: the polynomial sum_{k<=n} prod (a)_k / prod (b)_k z^k / k!",
    "0F0": "0F0(; ; z) = exp(z)",
    "1F0": "1F0(a; ; z) = (1 - z)^(-a)",
    "log": "2F1(1, 1; 2; z) = -log(1 - z)/z",
    "atan": "2F1(1/2, 1; 3/2; z) = atanh(sqrt(z))/sqrt(z) (atan(u)/u for z = -u^2)",
    "asin": "2F1(1/2, 1/2; 3/2; z) = asin(sqrt(z))/sqrt(z) (asinh(u)/u for z = -u^2)",
    "expm1": "1F1(1; 2; z) = (exp(z) - 1)/z",
    "bessel0F1": "0F1(; b; z) = Gamma(b) z^((1-b)/2) I_{b-1}(2 sqrt(z)) (J_{b-1}(2 sqrt(-z)) for z = -u)",
    "bessel1F1": "1F1(a; 2a; z) = Gamma(a + 1/2) exp(z/2) (z/4)^(1/2 - a) I_{a-1/2}(z/2)",
    "besselU": "U(a, 2a, z) = exp(z/2) z^(1/2 - a) K_{a-1/2}(z/2) / sqrt(pi)",
    "Upower": "U(a, a + 1, z) = z^(-a)",
    "Uerfc": "U(1/2, 1/2, z) = sqrt(pi) exp(z) erfc(sqrt(z))",
    "erf": "1F1(1/2; 3/2; z) = sqrt(pi) erfi(sqrt(z))/(2 sqrt(z)) (erf(u) for z = -u^2)",
    "gammaInc": "1F1(a; a + 1; -z) = a z^(-a) (Gamma(a) - Gamma(a, z)), Gamma(a, z) = z^a E_{1-a}(z); a not 0, -1, ...",
    "ellipticK": "2F1(1/2, 1/2; 1; m) = 2 K(m)/pi (parameter m)",
    "ellipticE": "2F1(-1/2, 1/2; 1; m) = 2 E(m)/pi (parameter m)",
    "legendre": "2F1(a, 1 - a; 1; z) = P_{-a}(1 - 2 z) (legendreP, Ferrers form, principal sheet; a not a non-positive integer)",
    "gauss": "2F1(a, b; c; 1) = Gamma(c) Gamma(c-a-b) / (Gamma(c-a) Gamma(c-b)) when Re(c - a - b) > 0",
    "kummer": "2F1(a, b; 1 + a - b; -1) = Gamma(1+a-b) Gamma(1+a/2) / (Gamma(1+a) Gamma(1+a/2-b))",
    "gauss2": "2F1(a, b; (a+b+1)/2; 1/2) = sqrt(pi) Gamma((a+b+1)/2) / (Gamma((a+1)/2) Gamma((b+1)/2))",
    "bailey": "2F1(a, 1-a; c; 1/2) = Gamma(c/2) Gamma((c+1)/2) / (Gamma((c+a)/2) Gamma((1+c-a)/2))",
}


# ---------------------------------------------------------------- exact parameter tests

def _frac(e):
    """The value of a real rational number expression, else None."""
    if e.kind != "number":
        return None
    try:
        v = e.to_python()
    except TypeError:
        return None
    return Fraction(v)


def _nonpos_int(e):
    """m when e is the integer -m <= 0, else None."""
    v = _frac(e)
    if v is not None and v.denominator == 1 and v <= 0:
        return int(-v)
    return None


def _positive_real_part(e):
    """True when Re(e) > 0 is decided (e an exact number), else False (not decided or not positive)."""
    r = api.re(e)
    v = _frac(r)
    return v is not None and v > 0


def _is(e, value) -> bool:
    v = _frac(e)
    return v is not None and v == Fraction(value)


def _gamma(e):
    """Gamma(e) with exact values at integers and half-integers (sqrt(pi) multiples)."""
    v = _frac(e)
    if v is not None and v.denominator == 2:
        n = v - Fraction(1, 2)          # Gamma(n + 1/2) = sqrt(pi) prod
        out = Fraction(1)
        if n >= 0:
            for k in range(int(n)):
                out *= Fraction(2 * k + 1, 2)
        else:
            for k in range(int(-n)):
                out /= Fraction(-2 * k - 1, 2)
        return api.rational(out.numerator, out.denominator, e.context) * api.sqrt(api.pi)
    return api.gamma(e)


def _neg_square(z):
    """u when z = -u^2 structurally (a product -1 * u^2 or c * u^2 with c = -s^2 rational), else None."""
    if z.kind == "mul":
        a = z.args
        coeff = Fraction(1)
        rest = []
        for f in a:
            v = _frac(f)
            if v is not None:
                coeff *= v
            else:
                rest.append(f)
        if coeff < 0 and len(rest) == 1 and rest[0].kind == "pow" and _is(rest[0].args[1], 2):
            c = -coeff
            num, den = _isqrt(c.numerator), _isqrt(c.denominator)
            if num is not None and den is not None:
                return api.rational(num, den, z.context) * rest[0].args[0]
    v = _frac(z)
    if v is not None and v < 0:
        num, den = _isqrt((-v).numerator), _isqrt((-v).denominator)
        if num is not None and den is not None:
            return api.rational(num, den, z.context)
    return None


def _isqrt(n):
    import math
    r = math.isqrt(n)
    return r if r * r == n else None


def _looks_negative(z) -> bool:
    v = _frac(z)
    if v is not None:
        return v < 0
    if z.kind == "mul":
        coeff = Fraction(1)
        for f in z.args:
            fv = _frac(f)
            if fv is not None:
                coeff *= fv
        return coeff < 0
    return False


# ---------------------------------------------------------------- description of a head

def describe(e):
    """(upper, lower, z, regularized, tricomi) of a hypergeometric head, else None."""
    if e.kind != "call" or e.head.orders:
        return None
    name, args = e.head.name, list(e.args)
    if name in _FIXED:
        p, reg = _FIXED[name]
        return args[:p], args[p:-1], args[-1], reg, False
    if name == "hypergeometricU":
        return [args[0]], [args[1]], args[2], False, True
    if name in ("hypergeometricPFQ", "hypergeometricPFQRegularized"):
        p, q = int(args[0].to_python()), int(args[1].to_python())
        return args[2:2 + p], args[2 + p:2 + p + q], args[-1], name.endswith("Regularized"), False
    return None


def _build(upper, lower, z, reg):
    fn = api.hypergeometricPFQRegularized if reg else api.hypergeometricPFQ
    return fn(upper, lower, z)


# ---------------------------------------------------------------- rules on the ordinary function

def _terminating(upper, lower, z, max_degree):
    ns = [m for m in (_nonpos_int(a) for a in upper) if m is not None]
    if not ns:
        return None
    n = min(ns)
    if n > max_degree:
        return None
    for b in lower:
        m = _nonpos_int(b)
        if m is not None and m < n:
            return None                      # a genuine pole: stays (ParameterPole when evaluated)
    ctx = z.context
    terms = [api.number(1, ctx)]
    coeff = []                               # factors of the k-th coefficient
    for k in range(1, n + 1):
        for a in upper:
            coeff.append(a + (k - 1))
        for b in lower:
            coeff.append((b + (k - 1)) ** -1)
        coeff.append(api.rational(1, k, ctx))
        terms.append(api.mul(*coeff, z ** k))
    return api.add(*terms)


def _ordinary(upper, lower, z, max_degree):
    """(closed form, rule) for the ordinary function, or None."""
    ctx = z.context
    one = api.number(1, ctx)
    p, q = len(upper), len(lower)
    t = _terminating(upper, lower, z, max_degree)
    if t is not None:
        return t, "terminating"
    if p == 0 and q == 0:
        return api.exp(z), "0F0"
    if p == 1 and q == 0:
        return (1 - z) ** (-upper[0]), "1F0"
    if p == 0 and q == 1:
        b = lower[0]
        if _nonpos_int(b) is not None:
            return None
        u = _neg_square(z)
        if _looks_negative(z):
            s = api.sqrt(-z) if u is None else u
            return _gamma(b) * s ** (1 - b) * api.besselJ(b - 1, 2 * s), "bessel0F1"
        s = api.sqrt(z)
        return _gamma(b) * s ** (1 - b) * api.besselI(b - 1, 2 * s), "bessel0F1"
    if p == 1 and q == 1:
        a, b = upper[0], lower[0]
        if _nonpos_int(b) is not None:
            return None
        if _is(a, 1) and _is(b, 2):
            return (api.exp(z) - 1) / z, "expm1"
        if _is(a, Fraction(1, 2)) and _is(b, Fraction(3, 2)):
            u = _neg_square(z)
            if u is not None:
                return api.sqrt(api.pi) * api.erf(u) / (2 * u), "erf"
            s = api.sqrt(z)
            return api.sqrt(api.pi) * api.erfi(s) / (2 * s), "erf"
        if (b - a) == one and _nonpos_int(a) is None:
            # 1F1(a; a+1; z) = a (-z)^(-a) (Gamma(a) - Gamma(a, -z)), Gamma(a, x) = x^a E_{1-a}(x)
            x = -z
            return a * x ** (-a) * _gamma(a) - a * api.expIntegralE(1 - a, x), "gammaInc"
        if b == 2 * a and _nonpos_int(a + Fraction(1, 2)) is None:
            nu = a - Fraction(1, 2)
            return (_gamma(a + Fraction(1, 2)) * api.exp(z / 2) * (z / 4) ** (-nu) * api.besselI(nu, z / 2)), "bessel1F1"
        return None
    if p == 2 and q == 1:
        c = lower[0]
        if _nonpos_int(c) is not None:
            return None
        pair = {(_frac(upper[0]), _frac(upper[1])), (_frac(upper[1]), _frac(upper[0]))}
        cv = _frac(c)
        if cv == 2 and (Fraction(1), Fraction(1)) in pair:
            return -api.log(1 - z) / z, "log"
        if cv == Fraction(3, 2) and (Fraction(1, 2), Fraction(1)) in pair:
            u = _neg_square(z)
            if u is not None:
                return api.atan(u) / u, "atan"
            s = api.sqrt(z)
            return api.atanh(s) / s, "atan"
        if cv == Fraction(3, 2) and (Fraction(1, 2), Fraction(1, 2)) in pair:
            u = _neg_square(z)
            if u is not None:
                return api.asinh(u) / u, "asin"
            s = api.sqrt(z)
            return api.asin(s) / s, "asin"
        if cv == 1 and (Fraction(1, 2), Fraction(1, 2)) in pair:
            return 2 * api.ellipticK(z) / api.pi, "ellipticK"
        if cv == 1 and (Fraction(-1, 2), Fraction(1, 2)) in pair:
            return 2 * api.ellipticE(z) / api.pi, "ellipticE"
        a, b = upper
        if cv == 1 and a + b == 1 and _nonpos_int(a) is None and _nonpos_int(b) is None:
            return api.legendreP(-a, 1 - 2 * z), "legendre"
        if _is(z, 1) and _positive_real_part(c - a - b):
            return _gamma(c) * _gamma(c - a - b) / (_gamma(c - a) * _gamma(c - b)), "gauss"
        if _is(z, -1):
            for x, y in ((a, b), (b, a)):
                if c == 1 + x - y:
                    args = [1 + x - y, 1 + x / 2, 1 + x, 1 + x / 2 - y]
                    if all(_nonpos_int(g) is None for g in args):
                        return (_gamma(args[0]) * _gamma(args[1]) / (_gamma(args[2]) * _gamma(args[3])), "kummer")
        if _is(z, Fraction(1, 2)):
            if c == (a + b + 1) / 2:
                args = [(a + 1) / 2, (b + 1) / 2]
                if all(_nonpos_int(g) is None for g in args):
                    return api.sqrt(api.pi) * _gamma(c) / (_gamma(args[0]) * _gamma(args[1])), "gauss2"
            for x, y in ((a, b), (b, a)):
                if y == 1 - x:
                    args = [(c + x) / 2, (1 + c - x) / 2]
                    if all(_nonpos_int(g) is None for g in args):
                        return _gamma(c / 2) * _gamma((c + 1) / 2) / (_gamma(args[0]) * _gamma(args[1])), "bailey"
    return None


def _tricomi(a, b, z):
    if b == a + 1:
        return z ** (-a), "Upower"
    if _is(a, Fraction(1, 2)) and _is(b, Fraction(1, 2)):
        return api.sqrt(api.pi) * api.exp(z) * api.erfc(api.sqrt(z)), "Uerfc"
    if b == 2 * a:
        nu = a - Fraction(1, 2)
        return api.exp(z / 2) * z ** (-nu) * api.besselK(nu, z / 2) / api.sqrt(api.pi), "besselU"
    return None


def _cancel(upper, lower):
    """Upper and lower parameters with equal pairs removed (not a non-positive integer)."""
    up, lo = list(upper), list(lower)
    changed = True
    while changed:
        changed = False
        for i, a in enumerate(up):
            if _nonpos_int(a) is not None:
                continue
            for j, b in enumerate(lo):
                if a == b:
                    del up[i]
                    del lo[j]
                    changed = True
                    break
            if changed:
                break
    return up, lo


def simplify_head(e, max_degree=200):
    """(closed form, [rules]) for one hypergeometric head, or None."""
    d = describe(e)
    if d is None:
        return None
    upper, lower, z, reg, tricomi = d
    if tricomi:
        r = _tricomi(upper[0], lower[0], z)
        return None if r is None else (r[0], [r[1]])
    rules = []
    up, lo = _cancel(upper, lower)
    if reg:
        # pFq~ = pFq / prod Gamma(b): only without lower poles (except terminating series, summed exactly)
        if any(_nonpos_int(b) is not None for b in lower):
            t = _terminating_regularized(upper, lower, z, max_degree)
            if t is not None:
                return t, ["terminating"]
            return _regularized_shift(upper, lower, z, max_degree)
        inv = api.mul(*[_gamma(b) ** -1 for b in lower]) if lower else api.number(1, z.context)
    else:
        inv = None
    if len(up) != len(upper):
        rules.append("cancel")
    r = _ordinary(up, lo, z, max_degree)
    if r is None:
        if not rules:
            return None
        out = _build(up, lo, z, False)
    else:
        out = r[0]
        rules.append(r[1])
    return (out if inv is None else inv * out), rules


def _regularized_shift(upper, lower, z, max_degree):
    """A regularized series with lower poles starts at k = K = max m_j + 1:
    pFq~(a; b; z) = z^K prod (a)_K / (K! prod Gamma(b + K)) (p+1)F(q+1)(a + K, 1; b + K, K + 1; z);
    applied only when the shifted ordinary function has a closed form."""
    K = max(m for m in (_nonpos_int(b) for b in lower) if m is not None) + 1
    ctx = z.context
    pre = [z ** K, api.rational(1, _fact(K), ctx)]
    for a in upper:
        for j in range(K):
            pre.append(a + j)
    for b in lower:
        pre.append(_gamma(b + K) ** -1)
    up0 = [a + K for a in upper] + [api.number(1, ctx)]
    up, lo = _cancel(up0, [b + K for b in lower] + [api.number(K + 1, ctx)])
    r = _ordinary(up, lo, z, max_degree)
    if r is None:
        return None
    return api.mul(*pre) * r[0], ["regularizedShift"] + (["cancel"] if len(up) < len(up0) else []) + [r[1]]


def _terminating_regularized(upper, lower, z, max_degree):
    """sum_k prod (a)_k z^k / (k! prod Gamma(b + k)) for a terminating series (0 terms at the poles)."""
    ns = [m for m in (_nonpos_int(a) for a in upper) if m is not None]
    if not ns or min(ns) > max_degree:
        return None
    n = min(ns)
    ctx = z.context
    terms = []
    for k in range(n + 1):
        f = [z ** k, api.rational(1, _fact(k), ctx)]
        zero = False
        for a in upper:
            for j in range(k):
                f.append(a + j)
        for b in lower:
            m = _nonpos_int(b + k)
            if m is not None:
                zero = True
                break
            f.append(_gamma(b + k) ** -1)
        if not zero:
            terms.append(api.mul(*f))
    return api.add(*terms) if terms else api.number(0, ctx)


def _fact(k):
    import math
    return math.factorial(k)


def simplify(expr, max_degree: int = 200, explain: bool = False):
    """Every hypergeometric head of ``expr`` with an applicable rule replaced by its closed form (bottom-up).
    ``explain=True`` returns (expr, [(head text, rules), ...])."""
    expr = api._as_expr(expr)
    memo = {}
    log = []

    def walk(e):
        key = e
        if key in memo:
            return memo[key]
        args = list(e.args) if e.kind in ("call", "add", "mul", "pow") else []
        if args:
            new = [walk(a) for a in args]
            if any(x is not y and not (x == y) for x, y in zip(new, args)):
                e = api.rebuild(e, new)
        r = simplify_head(e, max_degree) if e.kind == "call" else None
        if r is not None:
            log.append((api.to_text(e), r[1]))
            e = walk(r[0]) if r[0] != e else r[0]
        memo[key] = e
        return e

    out = walk(expr)
    return (out, log) if explain else out


def legendre_to_hyper(expr, regularized: bool = True):
    """Every legendreP / legendreQ head of ``expr`` written with hypergeometric heads (the inverse of the
    ``legendre`` rule of ``simplify``): P_n^m(x) of type 1 and 2 as (1 + x)^(m/2) (1 - x)^(-m/2) 2F1~(-n, n + 1; 1 - m;
    (1 - x)/2) (the powers taken separately, as Arb), type 3 with (x + 1)^(m/2) (x - 1)^(-m/2); Q_n^m(x) of type 3 (|x| > 1, Re x > 0) as
    exp(I m pi) sqrt(pi) Gamma(n + m + 1) (x^2 - 1)^(m/2) / (2^(n + 1) x^(n + m + 1)) 2F1~((n + m + 2)/2,
    (n + m + 1)/2; n + 3/2; 1/x^2); the Q of type 1 and 2 are left (they have no single hypergeometric form on
    (-1, 1)). ``hyper_simplify(legendre_to_hyper(e))`` returns to elementary forms where they exist."""
    expr = api._as_expr(expr)
    ctx = expr.context
    memo = {}

    def one(e):
        n, x = e.args[0], e.args[-1]
        m = e.args[1] if len(e.args) >= 3 else api.number(0, ctx)
        typ = e.args[2] if len(e.args) == 4 else api.number(1, ctx)
        if typ.kind != "number" or typ not in (1, 2, 3):
            return e
        t = int(typ.to_python())
        if e.name == "legendreP":
            half = api.rational(1, 2, ctx)
            if m == 0:
                return api.hypergeometricPFQ([-n, n + 1], [api.number(1, ctx)], (1 - x) / 2)
            fn = api.hypergeometricPFQRegularized if regularized else api.hypergeometricPFQ
            pref = ((x + 1) ** (m * half) * (x - 1) ** (-m * half) if t == 3
                    else (1 + x) ** (m * half) * (1 - x) ** (-m * half))
            if regularized:
                return pref * fn([-n, n + 1], [1 - m], (1 - x) / 2)
            return pref * fn([-n, n + 1], [1 - m], (1 - x) / 2) / api.gamma(1 - m)
        if t != 3:
            return e
        half = api.rational(1, 2, ctx)
        F = api.hypergeometricPFQRegularized([(n + m + 2) / 2, (n + m + 1) / 2], [n + api.rational(3, 2, ctx)], 1 / x ** 2)
        return (api.exp(api.I * m * api.pi) * api.sqrt(api.pi) * api.gamma(n + m + 1) * (x ** 2 - 1) ** (m * half)
                / (2 ** (n + 1) * x ** (n + m + 1)) * F)

    def walk(e):
        if e in memo:
            return memo[e]
        args = list(e.args) if e.kind in ("call", "add", "mul", "pow") else []
        if args:
            new = [walk(a) for a in args]
            if any(x is not y and not (x == y) for x, y in zip(new, args)):
                e = api.rebuild(e, new)
        if e.kind == "call" and e.name in ("legendreP", "legendreQ") and not e.head.orders:
            e = one(e)
        memo[e] = e
        return e

    return walk(expr)
