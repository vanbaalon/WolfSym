"""Integer and number-theoretic functions (core plan C8).

Python names are snake_case, script names camelCase (``factorInteger``, ``primeQ``, ...). Integer arguments
may be Python ints, ``Fraction``s or exact number ``Expr``s; results are Python ints, ``Fraction``s and
lists. FLINT (through ``wolfsymb._core``) factors and tests primes; everything else is exact integer arithmetic.

Argument policy (all functions):

- an exact integer (or a rational where the function accepts one) is evaluated;
- an expression with free symbols, which could still become an integer, comes back as the unevaluated call
  ``factorInteger(n)``;
- clearly invalid input raises a coded error: a float or ball is an ``ExactnessError`` (E_EXACTNESS), a
  non-integer number or an argument outside the function's domain an ``UnsupportedDomainError``
  (E_UNSUPPORTED_DOMAIN), an undefined value (a non-invertible ``power_mod``, inconsistent congruences) an
  ``UndefinedValueError`` (E_UNDEFINED), and a wrong argument kind a ``UsageError`` (E_USAGE).

Primality (``prime_q``): below 2**64 the test is deterministic (FLINT ``n_is_prime``). Above, the answer is the
Baillie-PSW test (``fmpz_is_probabprime_BPSW``): a composite answer is a proof; a prime answer is
"no counterexample to BPSW is known" and is not a proof. ``prime_q(n, proof=True)`` additionally proves
primality with FLINT's ``fmpz_is_prime`` (certificate-based, can be slow above a few hundred digits).
``prime_q(n, details=True)`` returns ``(answer, proved)``.
"""

from __future__ import annotations

import math
from fractions import Fraction

from . import _core, api
from .errors import ExactnessError, UndefinedValueError, UnsupportedDomainError, UsageError

__all__ = ["factor_integer", "prime_q", "next_prime", "prime", "prime_pi", "divisors", "divisor_sigma",
           "euler_phi", "moebius_mu", "jacobi_symbol", "kronecker_symbol", "power_mod", "chinese_remainder",
           "extended_gcd", "integer_digits", "continued_fraction", "from_continued_fraction", "convergents"]

# ------------------------------------------------------------------ argument handling


class _Symbolic(Exception):
    """Internal: the argument is symbolic and may still be an integer."""


def _free_symbol(e) -> bool:
    if e.kind == "symbol":
        return True
    if e.kind in ("number", "constant"):
        return False
    return any(_free_symbol(c) for c in e.args)


def _value(x, what="argument"):
    """int or Fraction for an exact number; raises _Symbolic for a symbolic expression."""
    if isinstance(x, bool):
        raise UsageError(f"{what}: a boolean is not an integer")
    if isinstance(x, int):
        return x
    if isinstance(x, Fraction):
        return int(x) if x.denominator == 1 else x
    if isinstance(x, (float, complex)) or isinstance(x, api.Ball):
        raise ExactnessError(f"{what}: exact input required, got {type(x).__name__}")
    if isinstance(x, api.Expr):
        if x.kind == "number":
            v = x.to_python()
            if isinstance(v, int):
                return v
            if isinstance(v, Fraction):
                return int(v) if v.denominator == 1 else v
            raise ExactnessError(f"{what}: exact rational input required")
        if _free_symbol(x):
            raise _Symbolic
        raise UnsupportedDomainError(f"{what}: {x} is not an exact integer or rational")
    raise UsageError(f"{what}: expected an exact integer, got {type(x).__name__}")


def _int(x, what="argument"):
    v = _value(x, what)
    if not isinstance(v, int):
        raise UnsupportedDomainError(f"{what}: an integer is required, got {v}")
    return v


def _unevaluated(name, *args):
    exprs = [a if isinstance(a, api.Expr) else api._as_expr(a) for a in args]
    return api.function(name, len(exprs), exprs[0].context)(*exprs)


def _guard(name, *args):
    """Decorator-free helper: returns (values, None) or (None, unevaluated call)."""
    try:
        return [_int(a) for a in args], None
    except _Symbolic:
        return None, _unevaluated(name, *args)


# ------------------------------------------------------------------ factorisation


def _factor_pos(n: int):
    """Prime factorisation of n >= 1 as [(p, e)] by increasing p."""
    if n == 1:
        return []
    if n < 4:
        return [(n, 1)]
    return [(int(p), e) for p, e in _core.nt_factor(str(n))]


def factor_integer(n):
    """Prime factorisation as [(prime, exponent)] by increasing prime (FLINT ``fmpz_factor``).

    Follows Mathematica's ``FactorInteger``: negative n gets (-1, 1) first, 0 gives [(0, 1)], 1 gives [],
    a rational p/q gives the primes of p with positive and those of q with negative exponents, merged in
    increasing prime order.

    Example: ``factor_integer(360)`` returns ``[(2, 3), (3, 2), (5, 1)]``.
    """
    try:
        v = _value(n, "n")
    except _Symbolic:
        return _unevaluated("factorInteger", n)
    num, den = (v, 1) if isinstance(v, int) else (v.numerator, v.denominator)
    if num == 0:
        return [(0, 1)]
    out = [(-1, 1)] if num < 0 else []
    merged = [(p, e) for p, e in _factor_pos(abs(num))] + [(p, -e) for p, e in _factor_pos(den)]
    return out + sorted(merged)


# ------------------------------------------------------------------ primes


def prime_q(n, proof=False, details=False):
    """True when |n| is a prime (as Mathematica's ``PrimeQ``, negative primes count); rationals that are
    not integers give False.

    Deterministic below 2**64; above that the Baillie-PSW test (no known counterexample; composite answers
    are certain). ``proof=True`` proves a prime answer with FLINT's ``fmpz_is_prime``. ``details=True``
    returns ``(answer, proved)``.

    Example: ``prime_q(2**127 - 1)`` is True and ``prime_q(561)`` is False (a Carmichael number).
    """
    try:
        v = _value(n, "n")
    except _Symbolic:
        return _unevaluated("primeQ", n)
    if not isinstance(v, int):
        res = (False, True)
    else:
        res = _core.nt_is_prime(str(abs(v)), bool(proof))
    return res if details else res[0]


def next_prime(n, k=1, proof=False):
    """The k-th prime greater than n (k < 0: the |k|-th prime less than n), as ``NextPrime``.

    n may be a rational (the floor is used where this makes no difference). Prime answers above 2**64 are
    BPSW-probable unless ``proof=True``.

    Example: ``next_prime(100)`` returns 101; ``next_prime(100, -2)`` returns 89.
    """
    try:
        v = _value(n, "n")
        k = _int(k, "k")
    except _Symbolic:
        return _unevaluated("nextPrime", n, k)
    if k == 0:
        raise UnsupportedDomainError("next_prime: k must be a nonzero integer")
    x = math.floor(v)
    if k > 0:
        for _ in range(k):
            x = int(_core.nt_next_prime(str(max(x, 1)), bool(proof)))
        return x
    c = math.ceil(v)
    for _ in range(-k):
        c -= 1
        while c >= 2 and not prime_q(c, proof=proof):
            c -= 1
        if c < 2:
            raise UnsupportedDomainError("next_prime: no prime below the argument")
    return c


def prime(n):
    """The n-th prime (1-based), for n up to 3*10**11 (prime counting plus a segmented sieve).

    Example: ``prime(10)`` returns 29.
    """
    vals, un = _guard("prime", n)
    if un is not None:
        return un
    if vals[0] < 1:
        raise UnsupportedDomainError("prime: the index must be a positive integer")
    return int(_core.nt_nth_prime(vals[0]))


def prime_pi(x):
    """Number of primes <= x (Lucy_Hedgehog sieve, O(x^(3/4))), for x up to 10**14; x may be rational.

    Example: ``prime_pi(1000)`` returns 168.
    """
    try:
        v = _value(x, "x")
    except _Symbolic:
        return _unevaluated("primePi", x)
    v = math.floor(v)
    return 0 if v < 2 else int(_core.nt_prime_pi(v))


# ------------------------------------------------------------------ arithmetic functions

_MAX_DIVISORS = 10 ** 6


def _nonzero_factor(name, n):
    if n == 0:
        raise UnsupportedDomainError(f"{name}: not defined for 0")
    return _factor_pos(abs(n))


def divisors(n):
    """Positive divisors of |n| in increasing order (n = 0 is an error).

    Example: ``divisors(12)`` returns ``[1, 2, 3, 4, 6, 12]``.
    """
    vals, un = _guard("divisors", n)
    if un is not None:
        return un
    f = _nonzero_factor("divisors", vals[0])
    count = 1
    for _, e in f:
        count *= e + 1
    if count > _MAX_DIVISORS:
        raise UnsupportedDomainError(f"divisors: {count} divisors exceed the limit {_MAX_DIVISORS}")
    if abs(vals[0]) < (1 << 62) and count > 64:
        return _core.nt_divisors([(int(p), int(e)) for p, e in f])
    out = [1]
    for p, e in f:
        out = [d * p ** i for d in out for i in range(e + 1)]
    return sorted(out)


def divisor_sigma(k, n):
    """Sum of the k-th powers of the positive divisors of |n| (Mathematica argument order; n = 0 is an error).
    A negative k gives a rational.

    Example: ``divisor_sigma(1, 12)`` returns 28.
    """
    vals, un = _guard("divisorSigma", k, n)
    if un is not None:
        return un
    k, n = vals
    f = _nonzero_factor("divisor_sigma", n)
    if k >= 0:
        r = 1
        for p, e in f:
            r *= (p ** (k * (e + 1)) - 1) // (p ** k - 1) if k else e + 1
        return r
    kk = -k
    num = 1
    for p, e in f:
        num *= (p ** (kk * (e + 1)) - 1) // (p ** kk - 1)
    r = Fraction(num, abs(n) ** kk)
    return int(r) if r.denominator == 1 else r


def euler_phi(n):
    """Euler's totient of |n| (phi(0) = 0, as Mathematica).

    Example: ``euler_phi(36)`` returns 12.
    """
    vals, un = _guard("eulerPhi", n)
    if un is not None:
        return un
    if vals[0] == 0:
        return 0
    r = 1
    for p, e in _factor_pos(abs(vals[0])):
        r *= (p - 1) * p ** (e - 1)
    return r


def moebius_mu(n):
    """Moebius function of |n| (mu(0) = 0, as Mathematica).

    Example: ``moebius_mu(30)`` returns -1.
    """
    vals, un = _guard("moebiusMu", n)
    if un is not None:
        return un
    if vals[0] == 0:
        return 0
    f = _factor_pos(abs(vals[0]))
    return 0 if any(e > 1 for _, e in f) else (-1) ** len(f)


# ------------------------------------------------------------------ symbols


def jacobi_symbol(n, m):
    """Jacobi symbol (n/m) for odd positive m (reduces to the Legendre symbol for prime m).

    Example: ``jacobi_symbol(2, 15)`` returns 1.
    """
    vals, un = _guard("jacobiSymbol", n, m)
    if un is not None:
        return un
    a, m = vals
    if m <= 0 or m % 2 == 0:
        raise UnsupportedDomainError("jacobi_symbol: m must be an odd positive integer (see kronecker_symbol)")
    return _jacobi(a, m)


def _jacobi(a, m):
    a %= m
    s = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if m % 8 in (3, 5):
                s = -s
        a, m = m, a
        if a % 4 == 3 and m % 4 == 3:
            s = -s
        a %= m
    return s if m == 1 else 0


def kronecker_symbol(n, m):
    """Kronecker symbol (n/m) for any integers (extends Jacobi to even, zero and negative m).

    Example: ``kronecker_symbol(3, 8)`` returns -1.
    """
    vals, un = _guard("kroneckerSymbol", n, m)
    if un is not None:
        return un
    a, m = vals
    if m == 0:
        return 1 if abs(a) == 1 else 0
    s = 1
    if m < 0:
        m = -m
        if a < 0:
            s = -1
    v = 0
    while m % 2 == 0:
        m //= 2
        v += 1
    if v:
        if a % 2 == 0:
            return 0
        if v % 2 and a % 8 in (3, 5):
            s = -s
    return s * _jacobi(a, m) if m > 1 else s


# ------------------------------------------------------------------ modular arithmetic


def power_mod(a, b, m):
    """a**b mod m in 0..m-1 for m >= 1; a negative b uses the modular inverse of a.

    A non-invertible a with negative b raises ``UndefinedValueError``.

    Example: ``power_mod(3, -1, 7)`` returns 5 (3*5 = 15 = 1 mod 7).
    """
    vals, un = _guard("powerMod", a, b, m)
    if un is not None:
        return un
    a, b, m = vals
    if m < 1:
        raise UnsupportedDomainError("power_mod: the modulus must be a positive integer")
    try:
        if b >= 0 and m.bit_length() > 64:
            return int(_core.nt_power_mod(str(a), str(b), str(m)))
        return pow(a, b, m)
    except ValueError:
        raise UndefinedValueError(f"power_mod: {a} is not invertible modulo {m}") from None


def extended_gcd(*args):
    """(g, [s1, ..., sk]) with g = gcd(a1..ak) >= 0 and g = s1*a1 + ... + sk*ak (Bezout coefficients),
    as Mathematica's ``ExtendedGCD``.

    Example: ``extended_gcd(12, 18)`` returns ``(6, [-1, 1])``.
    """
    if len(args) < 2:
        raise UsageError("extended_gcd needs at least two integers")
    vals, un = _guard("extendedGCD", *args)
    if un is not None:
        return un
    g, coeffs = vals[0], [1]
    if g < 0:
        g, coeffs = -g, [-1]
    for b in vals[1:]:
        r0, r1, s0, s1, t0, t1 = g, b, 1, 0, 0, 1
        while r1:
            q = r0 // r1
            r0, r1, s0, s1, t0, t1 = r1, r0 - q * r1, s1, s0 - q * s1, t1, t0 - q * t1
        if r0 < 0:
            r0, s0, t0 = -r0, -s0, -t0
        g, coeffs = r0, [c * s0 for c in coeffs] + [t0]
    return g, coeffs


def chinese_remainder(remainders, moduli):
    """Smallest non-negative x with x = r_i (mod m_i) for all i; the moduli need not be coprime.

    Inconsistent congruences raise ``UndefinedValueError``; the result is in 0..lcm(m)-1.

    Example: ``chinese_remainder([2, 3, 2], [3, 5, 7])`` returns 23.
    """
    rs, ms = list(remainders), list(moduli)
    if len(rs) != len(ms) or not rs:
        raise UsageError("chinese_remainder: need equal, non-empty remainder and modulus lists")
    try:
        rs = [_int(r, "remainder") for r in rs]
        ms = [_int(m, "modulus") for m in ms]
    except _Symbolic:
        return _unevaluated("chineseRemainder", _list_expr(remainders), _list_expr(moduli))
    if any(m < 1 for m in ms):
        raise UnsupportedDomainError("chinese_remainder: moduli must be positive integers")
    x, mod = rs[0] % ms[0], ms[0]
    for r, m in zip(rs[1:], ms[1:]):
        g, (s, _t) = extended_gcd(mod, m)
        if (r - x) % g:
            raise UndefinedValueError(f"chinese_remainder: the congruences are inconsistent (mod {g})")
        lcm = mod // g * m
        x = (x + mod * (((r - x) // g * s) % (m // g))) % lcm
        mod = lcm
    return x


def _list_expr(items):
    return api.function("list", len(items), api._as_expr(items[0]).context if items else None)(
        *[api._as_expr(i) for i in items])


# ------------------------------------------------------------------ digits


def integer_digits(n, base=10, length=None):
    """Digits of |n| in the given base (most significant first); 0 gives [0].

    With ``length`` the list is padded on the left with zeros or truncated to the last digits, as
    Mathematica's ``IntegerDigits[n, b, len]``.

    Example: ``integer_digits(255, 2)`` returns ``[1, 1, 1, 1, 1, 1, 1, 1]``.
    """
    try:
        n = _int(n, "n")
        base = _int(base, "base")
        length = None if length is None else _int(length, "length")
    except _Symbolic:
        return _unevaluated("integerDigits", n, base) if length is None else _unevaluated(
            "integerDigits", n, base, length)
    if base < 2:
        raise UnsupportedDomainError("integer_digits: the base must be an integer >= 2")
    if length is not None and length < 0:
        raise UnsupportedDomainError("integer_digits: length must be non-negative")
    n = abs(n)
    digits = []
    if base == 10:
        digits = [int(c) for c in str(n)] if n else [0]
    else:
        while n:
            n, r = divmod(n, base)
            digits.append(r)
        digits = digits[::-1] or [0]
    if length is not None:
        digits = digits[-length:] if length else []
        digits = [0] * (length - len(digits)) + digits
    return digits


# ------------------------------------------------------------------ quadratic irrationals


class _QI:
    """Element a + b*sqrt(d) of Q(sqrt d), d a squarefree integer > 1 (b = 0 allowed with any d)."""

    __slots__ = ("a", "b", "d")

    def __init__(self, a, b=0, d=1):
        self.a, self.b, self.d = Fraction(a), Fraction(b), d
        if self.b == 0:
            self.d = 1

    def _unify(self, o):
        if self.b == 0:
            return o.d
        if o.b == 0 or o.d == self.d:
            return self.d
        raise UnsupportedDomainError("continued_fraction: only one square root radicand is supported")

    def __add__(self, o):
        d = self._unify(o)
        return _QI(self.a + o.a, self.b + o.b, d)

    def __mul__(self, o):
        if self.a == 0 and o.a == 0 and self.b and o.b and self.d != o.d:     # sqrt(d1) * sqrt(d2)
            s, d = _squarefree(self.d * o.d)
            return _QI(0, self.b * o.b * s, d) if d > 1 else _QI(self.b * o.b * s)
        d = self._unify(o)
        return _QI(self.a * o.a + self.b * o.b * d, self.a * o.b + self.b * o.a, d)

    def inverse(self):
        n = self.a ** 2 - self.b ** 2 * self.d
        if n == 0:
            raise UnsupportedDomainError("division by zero")
        return _QI(self.a / n, -self.b / n, self.d)


def _squarefree(n: int):
    """n >= 1 -> (s, d) with n = s*s*d, d squarefree (up to 128 bits; beyond that d only loses small squares)."""
    if n.bit_length() > 128:
        # a huge radicand (e.g. from a long period): remove small square factors and a perfect-square cofactor
        # only; the radicand then need not be squarefree, which is still an exact expression
        s = 1
        for p in range(2, 2000):
            while n % (p * p) == 0:
                n //= p * p
                s *= p
        r = math.isqrt(n)
        return (s * r, 1) if r * r == n else (s, n)
    s, d = 1, 1
    for p, e in _factor_pos(n):
        s *= p ** (e // 2)
        d *= p ** (e % 2)
    return s, d


def _to_qi(e):
    """Exact Expr in Q(sqrt d) -> _QI, or raise UnsupportedDomainError."""
    k = e.kind
    if k == "number":
        v = e.to_python()
        if isinstance(v, (int, Fraction)):
            return _QI(v)
    elif k == "add":
        r = _QI(0)
        for c in e.args:
            r = r + _to_qi(c)
        return r
    elif k == "mul":
        r = _QI(1)
        for c in e.args:
            r = r * _to_qi(c)
        return r
    elif k == "pow":
        base, ex = e.args
        if ex.kind == "number":
            q = ex.to_python()
            if isinstance(q, int):
                b = _to_qi(base)
                r = _QI(1)
                for _ in range(abs(q)):
                    r = r * b
                return r if q >= 0 else r.inverse()
            if q == Fraction(1, 2) and base.kind == "number":
                v = base.to_python()
                if isinstance(v, (int, Fraction)) and v > 0:
                    v = Fraction(v)
                    s, d = _squarefree(v.numerator * v.denominator)
                    return _QI(0, Fraction(s, v.denominator), d) if d > 1 else _QI(Fraction(s, v.denominator))
    raise UnsupportedDomainError(f"{e} is not a rational or quadratic irrational")


def _qi_expr(x: _QI):
    e = api.rational(x.a.numerator, x.a.denominator)
    if x.b != 0:
        e = e + api.rational(x.b.numerator, x.b.denominator) * api.sqrt(api.number(x.d))
    return e


def _cf_rational(v: Fraction):
    out = []
    p, q = v.numerator, v.denominator
    while q:
        a, r = divmod(p, q)
        out.append(a)
        p, q = q, r
    return out


def _cf_quadratic(x: _QI, limit=None):
    """(preperiod, period) of the continued fraction of an irrational x = a + b sqrt(d)."""
    den = math.lcm(x.a.denominator, x.b.denominator)
    a1, b1 = int(x.a * den), int(x.b * den)
    P, Q, N = (a1, den, b1 * b1 * x.d) if b1 > 0 else (-a1, -den, b1 * b1 * x.d)
    # make Q divide N - P^2
    c = abs(Q)
    P, Q, N = P * c, Q * c, N * c * c
    if abs(P) < (1 << 62) and abs(Q) < (1 << 62) and N.bit_length() <= 100:
        terms, j = _core.nt_cf_quadratic(P, Q, str(N), -1 if limit is None else limit)
        if j < 0:
            return terms, None
        pre, per = terms[:j], terms[j:]
        if not pre:
            pre, per = per[:1], per[1:] + per[:1]
        return pre, per
    r = math.isqrt(N)
    seen, terms = {}, []
    while (P, Q) not in seen:
        seen[(P, Q)] = len(terms)
        a = (P + r) // Q if Q > 0 else (-P - r - 1) // (-Q)
        terms.append(a)
        P = a * Q - P
        Q = (N - P * P) // Q
        if limit is not None and len(terms) >= limit:
            return terms, None
    j = seen[(P, Q)]
    pre, per = terms[:j], terms[j:]
    if not pre:                          # keep a0 outside the period, as {a0, {period}}
        pre, per = per[:1], per[1:] + per[:1]
    return pre, per


def _cf_numeric(expr, n):
    """First n terms of the continued fraction of a constant Expr, from certified balls."""
    digits = max(30, 2 * n + 20)
    for _ in range(12):
        b = api.evaluate(expr, backend="arb", digits=digits)
        if getattr(b, "imag", 0) not in (0, "0", 0.0) and float(b.imag) != 0.0:
            raise UnsupportedDomainError("continued_fraction: the number must be real")
        text = b.real
        dec = len(text.split(".")[1]) if "." in text else 0
        mid = Fraction(text)
        rad = Fraction(b.radius_exact) + Fraction(1, 10 ** dec)
        lo, hi = _cf_rational(mid - rad), _cf_rational(mid + rad)
        k = 0
        while k < min(len(lo), len(hi)) and lo[k] == hi[k]:
            k += 1
        if k > n:
            return lo[:n]
        digits *= 2
    raise UnsupportedDomainError("continued_fraction: could not certify the requested number of terms")


def continued_fraction(x, n=None):
    """Continued fraction terms [a0, a1, ...].

    - A rational gives its finite expansion exactly (the last term > 1 unless x is an integer).
    - A quadratic irrational (an exact expression in Q(sqrt d), e.g. ``(1 + sqrt(5))/2``) gives the
      periodic form ``[a0, ..., ak, [period]]`` exactly (Mathematica's ``{a0, {period}}`` layout); with
      ``n`` the first n terms as a flat list.
    - Another real constant (``pi``, ``E``) needs ``n``; the terms are certified with Arb balls.

    Example: ``continued_fraction(Fraction(415, 93))`` returns ``[4, 2, 6, 7]``.
    """
    try:
        n = None if n is None else _int(n, "n")
        if isinstance(x, api.Expr) and x.kind != "number" and not _free_symbol(x):
            v = None                      # an exact constant: quadratic irrational or numeric
        else:
            v = _value(x, "x")
    except _Symbolic:
        return _unevaluated("continuedFraction", x) if n is None else _unevaluated("continuedFraction", x, n)
    if n is not None and n < 0:
        raise UnsupportedDomainError("continued_fraction: n must be non-negative")
    if v is not None:
        terms = _cf_rational(Fraction(v))
        return terms if n is None else terms[:n]
    try:
        q = _to_qi(x)
    except UnsupportedDomainError:
        if n is None:
            raise UnsupportedDomainError(
                f"continued_fraction: {x} is not rational or a quadratic irrational; give n") from None
        return _cf_numeric(x, n)
    if q.b == 0:
        terms = _cf_rational(q.a)
        return terms if n is None else terms[:n]
    if n is None:
        pre, per = _cf_quadratic(q)
        return pre + [per]
    pre, per = _cf_quadratic(q)
    seq = list(pre)
    while len(seq) < n:
        seq += per
    return seq[:n]


def _split_cf(terms):
    terms = list(terms)
    if terms and isinstance(terms[-1], (list, tuple)):
        per = [_int(t, "term") for t in terms[-1]]
        if not per:
            raise UsageError("from_continued_fraction: the period must be non-empty")
        pre = [_int(t, "term") for t in terms[:-1]]
        if any(t < 1 for t in per) or any(t < 1 for t in pre[1:]):
            raise UnsupportedDomainError("from_continued_fraction: periodic terms must be positive")
        return pre, per
    return [_int(t, "term") for t in terms], None


def from_continued_fraction(terms):
    """The value of a continued fraction.

    A finite list gives the exact rational (an int or ``Fraction``); a list ending in a list,
    ``[a0, ..., ak, [b0, ..., bm]]``, is periodic and gives the exact quadratic irrational as an ``Expr``.
    Round trip: ``from_continued_fraction(continued_fraction(x)) == x`` for rationals and quadratic irrationals.

    Example: ``from_continued_fraction([1, [1]])`` is the golden ratio ``(sqrt(5) + 1)/2``.
    """
    try:
        pre, per = _split_cf(terms)
    except _Symbolic:
        return _unevaluated("fromContinuedFraction", _list_expr(list(terms)))
    if per is None:
        if not pre:
            raise UsageError("from_continued_fraction: empty list")
        x = Fraction(pre[-1])
        for a in reversed(pre[:-1]):
            if x == 0:
                raise UndefinedValueError("from_continued_fraction: division by zero")
            x = a + 1 / x
        return int(x) if x.denominator == 1 else x
    # y = [per, y]: matrix (p, p'; q, q') over the period gives y = (p y + p') / (q y + q')
    p, pp, q, qq = 1, 0, 0, 1
    for a in per:
        p, pp, q, qq = a * p + pp, p, a * q + qq, q
    # q y^2 + (qq - p) y - pp = 0, positive root
    disc = (qq - p) ** 2 + 4 * q * pp
    s, d = _squarefree(disc)
    y = _QI(Fraction(p - qq, 2 * q), Fraction(s, 2 * q), d)
    x = y
    for a in reversed(pre):
        x = _QI(a) + x.inverse()
    return _qi_expr(x)


def convergents(x, n=None):
    """Convergents p_k/q_k of a continued fraction as ``Fraction``s (ints when exact).

    ``x`` is a list of terms, a rational (all convergents of its expansion) or a quadratic irrational or
    constant with ``n`` (the first n). For ``n`` given, a list or rational is cut to n convergents.

    Example: ``convergents([1, 2, 2, 2])`` returns ``[1, 3/2, 7/5, 17/12]``.
    """
    if isinstance(x, (list, tuple)):
        terms = [_int(t, "term") for t in x]
    else:
        terms = continued_fraction(x, n)
        if isinstance(terms, api.Expr):
            return _unevaluated("convergents", x) if n is None else _unevaluated("convergents", x, n)
        if terms and isinstance(terms[-1], list):
            raise UsageError("convergents: an infinite expansion needs the number of terms n")
    if n is not None:
        terms = terms[:_int(n, "n")]
    out, (p0, q0), (p1, q1) = [], (1, 0), (0, 1)
    for a in terms:
        p0, q0, p1, q1 = a * p0 + p1, a * q0 + q1, p0, q0
        out.append(Fraction(p0, q0) if q0 != 1 else p0)
    return [int(c) if isinstance(c, Fraction) and c.denominator == 1 else c for c in out]


# ------------------------------------------------------------------ script (.ws) bindings


def _script_value(v):
    """Python result -> script value: tuples become lists, fractions exact rationals."""
    if isinstance(v, (list, tuple)):
        return [_script_value(i) for i in v]
    if isinstance(v, Fraction):
        return api.rational(v.numerator, v.denominator)
    return v


def _script(f):
    return lambda *args, **kw: _script_value(f(*args, **kw))


SCRIPT_FUNCTIONS = {
    "factorInteger": _script(factor_integer), "primeQ": _script(prime_q), "nextPrime": _script(next_prime),
    "prime": _script(prime), "primePi": _script(prime_pi), "divisors": _script(divisors),
    "divisorSigma": _script(divisor_sigma), "eulerPhi": _script(euler_phi), "moebiusMu": _script(moebius_mu),
    "jacobiSymbol": _script(jacobi_symbol), "kroneckerSymbol": _script(kronecker_symbol),
    "powerMod": _script(power_mod), "chineseRemainder": _script(chinese_remainder),
    "extendedGCD": _script(extended_gcd), "integerDigits": _script(integer_digits),
    "continuedFraction": _script(continued_fraction), "fromContinuedFraction": _script(from_continued_fraction),
    "convergents": _script(convergents),
}
