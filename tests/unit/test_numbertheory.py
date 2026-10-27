"""Core plan C8: integer and number-theoretic functions."""
import math
from fractions import Fraction

import pytest

import wolfsymb as ws
from wolfsymb import api
from wolfsymb.errors import ExactnessError, UndefinedValueError, UnsupportedDomainError, UsageError
from wolfsymb.numbertheory import *  # noqa: F401,F403

BIG = 3 ** 140 * 7 ** 25 * 1000003      # well above 2^200
N_SYM, = api.symbols("n")
CARMICHAEL = [561, 1105, 1729, 2465, 2821, 6601, 8911, 41041, 825265, 321197185]


def product(f):
    r = Fraction(1)
    for p, e in f:
        r *= Fraction(p) ** e
    return r


def test_factor_integer_signs_and_rationals():
    assert factor_integer(360) == [(2, 3), (3, 2), (5, 1)]
    assert factor_integer(-12) == [(-1, 1), (2, 2), (3, 1)]
    assert factor_integer(0) == [(0, 1)] and factor_integer(1) == [] and factor_integer(-1) == [(-1, 1)]
    assert factor_integer(Fraction(-3, 4)) == [(-1, 1), (2, -2), (3, 1)]
    assert factor_integer(api.rational(5, 6)) == [(2, -1), (3, -1), (5, 1)]


def test_factor_integer_big():
    f = factor_integer(BIG)
    assert f == [(3, 140), (7, 25), (1000003, 1)]
    n = 2 ** 200 + 1
    f = factor_integer(n)
    assert product(f) == n and all(prime_q(p) for p, _ in f)
    assert factor_integer(2 ** 89 - 1) == [(2 ** 89 - 1, 1)]


def test_prime_q():
    assert [p for p in range(30) if prime_q(p)] == [2, 3, 5, 7, 11, 13, 17, 19, 23, 29]
    assert prime_q(-7) and not prime_q(-1) and not prime_q(0) and not prime_q(1)
    assert not prime_q(Fraction(1, 2))
    for c in CARMICHAEL:                      # Fermat pseudoprimes to every coprime base
        assert not prime_q(c)
    assert not prime_q(2047) and not prime_q(3215031751)   # strong pseudoprimes to small bases
    assert prime_q(2 ** 127 - 1) and prime_q(2 ** 521 - 1)
    assert not prime_q(2 ** 128 + 1)
    assert prime_q(2 ** 127 - 1, details=True) == (True, False)       # BPSW, not proved
    assert prime_q(2 ** 127 - 1, proof=True, details=True) == (True, True)
    assert prime_q(97, details=True) == (True, True)                  # deterministic below 2^64
    assert not prime_q((2 ** 89 - 1) * (2 ** 107 - 1))


def test_next_prime_prime_pi():
    assert next_prime(100) == 101 and next_prime(-5) == 2 and next_prime(2) == 3
    assert next_prime(100, 3) == 107 and next_prime(100, -1) == 97 and next_prime(100, -2) == 89
    assert next_prime(Fraction(7, 2)) == 5
    p = next_prime(2 ** 200)
    assert p > 2 ** 200 and prime_q(p) and not any(prime_q(q) for q in range(2 ** 200 + 1, p))
    assert [prime(i) for i in range(1, 11)] == [2, 3, 5, 7, 11, 13, 17, 19, 23, 29]
    assert prime(10 ** 6) == 15485863
    assert prime_pi(1000) == 168 and prime_pi(1) == 0 and prime_pi(2) == 1 and prime_pi(10 ** 7) == 664579
    assert prime_pi(Fraction(29, 1)) == 10 and prime_pi(Fraction(57, 2)) == 9
    with pytest.raises(UnsupportedDomainError):
        prime(0)


def test_divisors_sigma():
    assert divisors(12) == [1, 2, 3, 4, 6, 12] and divisors(-12) == divisors(12) and divisors(1) == [1]
    assert divisor_sigma(1, 12) == 28 and divisor_sigma(0, 12) == 6 and divisor_sigma(2, 10) == 130
    assert divisor_sigma(-1, 6) == 2 and divisor_sigma(-1, 4) == Fraction(7, 4)
    for n in (360, 2 ** 10, 9973 * 2 ** 7):
        d = divisors(n)
        assert divisor_sigma(1, n) == sum(d) and divisor_sigma(0, n) == len(d)
        assert divisor_sigma(3, n) == sum(x ** 3 for x in d)
    with pytest.raises(UnsupportedDomainError):
        divisors(0)
    assert divisor_sigma(1, 2 ** 100 * 3) == (2 ** 101 - 1) * 4


def test_phi_mu_multiplicative():
    assert euler_phi(36) == 12 and euler_phi(1) == 1 and euler_phi(0) == 0 and euler_phi(-10) == 4
    assert euler_phi(97) == 96
    for a, b in [(8, 9), (35, 12), (101, 103), (2 ** 20, 3 ** 10)]:
        assert math.gcd(a, b) == 1
        assert euler_phi(a * b) == euler_phi(a) * euler_phi(b)
        assert moebius_mu(a * b) == moebius_mu(a) * moebius_mu(b)
    for n in (1, 2, 30, 360, 997 * 991, 2 ** 5 * 3 ** 3 * 5):
        assert sum(euler_phi(d) for d in divisors(n)) == n                     # Gauss
        assert sum(moebius_mu(d) for d in divisors(n)) == (1 if n == 1 else 0)
    assert [moebius_mu(n) for n in (1, 2, 4, 6, 30, 12, 0)] == [1, -1, 0, 1, -1, 0, 0]
    assert euler_phi(BIG) == 2 * 3 ** 139 * 6 * 7 ** 24 * 1000002


def test_jacobi_kronecker():
    for p in (3, 5, 7, 11, 13, 101):
        squares = {x * x % p for x in range(1, p)}
        for a in range(1, p):
            assert jacobi_symbol(a, p) == (1 if a in squares else -1)
        assert jacobi_symbol(p, p) == 0
    assert jacobi_symbol(2, 15) == 1 and jacobi_symbol(5, 21) == 1 and jacobi_symbol(-1, 7) == -1
    m = 3 * 5 * 7 * 11
    assert all(jacobi_symbol(a, m) == jacobi_symbol(a, 3) * jacobi_symbol(a, 5) * jacobi_symbol(a, 7) * jacobi_symbol(a, 11)
               for a in range(0, 40))
    p = 2 ** 127 - 1
    assert jacobi_symbol(pow(12345, 2, p), p) == 1                         # Euler criterion on a square
    assert [kronecker_symbol(a, 2) for a in range(1, 9)] == [1, 0, -1, 0, -1, 0, 1, 0]
    assert kronecker_symbol(3, 8) == -1 and kronecker_symbol(-1, -1) == -1 and kronecker_symbol(5, 0) == 0
    assert kronecker_symbol(1, 0) == 1
    for a in range(-20, 21):
        for m in (1, 3, 9, 15):
            assert kronecker_symbol(a, m) == jacobi_symbol(a, m)
        assert kronecker_symbol(a, 12) == kronecker_symbol(a, 4) * kronecker_symbol(a, 3)
    with pytest.raises(UnsupportedDomainError):
        jacobi_symbol(3, 8)


def test_power_mod():
    assert power_mod(3, 4, 7) == 4 and power_mod(3, -1, 7) == 5 and power_mod(2, 0, 1) == 0
    p = 2 ** 127 - 1
    assert power_mod(5, p - 1, p) == 1                                       # Fermat
    a = 123456789123456789
    inv = power_mod(a, -1, p)
    assert a * inv % p == 1 and power_mod(a, -3, p) == pow(inv, 3, p)
    with pytest.raises(UndefinedValueError):
        power_mod(4, -1, 8)
    with pytest.raises(UnsupportedDomainError):
        power_mod(2, 3, 0)
    assert power_mod(-3, 3, 10) == 3


def test_extended_gcd_and_crt():
    for a, b in [(12, 18), (240, 46), (-35, 15), (0, 5), (7, 0), (0, 0), (BIG, 2 ** 200 + 1), (-BIG, 12345)]:
        g, (s, t) = extended_gcd(a, b)
        assert g == math.gcd(a, b) and s * a + t * b == g
    g, c = extended_gcd(12, 18, 27, 100)
    assert g == 1 and sum(x * y for x, y in zip(c, (12, 18, 27, 100))) == 1
    assert chinese_remainder([2, 3, 2], [3, 5, 7]) == 23
    assert chinese_remainder([1, 3], [4, 6]) == 9                            # non-coprime, consistent
    with pytest.raises(UndefinedValueError):
        chinese_remainder([1, 2], [4, 6])
    primes = [next_prime(10 ** 40 + 10 ** 38 * i) for i in range(4)]
    x = BIG
    rs = [x % p for p in primes]
    assert chinese_remainder(rs, primes) == x % math.prod(primes)
    big_x = 7 ** 300
    mods = [2 ** 61 - 1, 2 ** 89 - 1, 2 ** 107 - 1, 2 ** 127 - 1, 2 ** 521 - 1]
    assert chinese_remainder([big_x % m for m in mods], mods) == big_x % math.prod(mods)


def test_integer_digits():
    assert integer_digits(255, 2) == [1] * 8 and integer_digits(0) == [0] and integer_digits(-123) == [1, 2, 3]
    assert integer_digits(123, 10, 5) == [0, 0, 1, 2, 3] and integer_digits(12345, 10, 3) == [3, 4, 5]
    d = integer_digits(BIG, 7)
    assert sum(c * 7 ** i for i, c in enumerate(reversed(d))) == BIG
    d = integer_digits(BIG)
    assert int("".join(map(str, d))) == BIG and integer_digits(255, 16) == [15, 15]
    with pytest.raises(UnsupportedDomainError):
        integer_digits(5, 1)


def test_continued_fraction_rational_round_trip():
    assert continued_fraction(Fraction(415, 93)) == [4, 2, 6, 7]
    assert continued_fraction(7) == [7] and continued_fraction(Fraction(-7, 3)) == [-3, 1, 2]
    assert continued_fraction(Fraction(415, 93), 2) == [4, 2]
    for q in [Fraction(415, 93), Fraction(-7, 3), Fraction(3, 1), Fraction(BIG, 2 ** 200 + 1), Fraction(1, 10 ** 60)]:
        assert from_continued_fraction(continued_fraction(q)) == q
    assert convergents([1, 2, 2, 2]) == [1, Fraction(3, 2), Fraction(7, 5), Fraction(17, 12)]
    c = convergents(Fraction(415, 93))
    assert c[-1] == Fraction(415, 93) and c[0] == 4
    for a, b in zip(c, c[1:]):                                              # |p q' - p' q| = 1
        a, b = Fraction(a), Fraction(b)
        assert abs(a.numerator * b.denominator - b.numerator * a.denominator) == 1


def test_continued_fraction_quadratic():
    s2, s5 = api.sqrt(api.number(2)), api.sqrt(api.number(5))
    phi = (1 + s5) / 2
    assert continued_fraction(s2) == [1, [2]]
    assert continued_fraction(phi) == [1, [1]]
    assert continued_fraction(api.sqrt(api.number(23))) == [4, [1, 3, 1, 8]]
    assert continued_fraction(api.sqrt(api.number(23)), 7) == [4, 1, 3, 1, 8, 1, 3]
    assert continued_fraction(1 / (1 + s2)) == [0, [2]]
    assert continued_fraction(-s2) == [-2, 1, 1, [2]]
    assert continued_fraction(s2 / 2 + Fraction(1, 3))[0] == 1
    for e in [s2, phi, api.sqrt(api.number(13)) / 5 - 3, (3 - api.sqrt(api.number(7))) / 4, api.sqrt(api.number(94))]:
        back = from_continued_fraction(continued_fraction(e))
        assert api.simplify(back - e) == 0
    assert api.simplify(from_continued_fraction([1, [1]]) - phi) == 0
    assert from_continued_fraction([1, [2]]) == s2
    assert str(from_continued_fraction([3, [1, 2]])) == "sqrt(3) + 2"
    assert convergents(s2, 5) == [1, Fraction(3, 2), Fraction(7, 5), Fraction(17, 12), Fraction(41, 29)]
    assert convergents(phi, 6)[-1] == Fraction(13, 8)
    # Pell: the convergents of sqrt(d) contain the fundamental solution of x^2 - d y^2 = 1
    d = 61
    sols = [c for c in convergents(api.sqrt(api.number(d)), 25) if isinstance(c, Fraction)
            and c.numerator ** 2 - d * c.denominator ** 2 == 1]
    assert sols[0] == Fraction(1766319049, 226153980)


def test_continued_fraction_constants():
    assert continued_fraction(api.pi, 8) == [3, 7, 15, 1, 292, 1, 1, 1]
    assert continued_fraction(api.E, 8) == [2, 1, 2, 1, 1, 4, 1, 1]
    assert len(continued_fraction(api.pi, 60)) == 60
    with pytest.raises(UnsupportedDomainError):
        continued_fraction(api.pi)


def test_symbolic_and_invalid_input():
    for f in (factor_integer, prime_q, next_prime, prime, prime_pi, divisors, euler_phi, moebius_mu,
              integer_digits, continued_fraction):
        r = f(N_SYM)
        assert isinstance(r, api.Expr) and "n" in str(r), f.__name__
    assert str(factor_integer(N_SYM)) == "factorInteger(n)"
    assert str(power_mod(N_SYM, 2, 7)) == "powerMod(n, 2, 7)"
    assert isinstance(jacobi_symbol(2, N_SYM), api.Expr)
    assert isinstance(chinese_remainder([N_SYM, 1], [3, 5]), api.Expr)
    for bad in (2.5, 1j):
        with pytest.raises(ExactnessError):
            factor_integer(bad)
    with pytest.raises(UsageError):
        factor_integer("12")
    with pytest.raises(UsageError):
        factor_integer(True)
    with pytest.raises(UnsupportedDomainError):
        euler_phi(Fraction(1, 2))
    with pytest.raises(UnsupportedDomainError):
        divisors(api.pi)
    try:
        euler_phi(Fraction(1, 2))
    except UnsupportedDomainError as err:
        assert err.code == "E_UNSUPPORTED_DOMAIN"
    assert euler_phi(api.number(36)) == 12 and factor_integer(api.number(12)) == [(2, 2), (3, 1)]


def test_script_values():
    from wolfsymb.script import Interpreter
    import io
    buf = io.StringIO()
    it = Interpreter(buf, echo=True)
    it.run("factorInteger(-360)\nprimeQ({2,4,7})\nextendedGCD(12,18)\nchineseRemainder({2,3,2},{3,5,7})\n"
           "continuedFraction(sqrt(2))\nconvergents({1,2,2,2})\nfactorInteger(n)\n", "<t>")
    text = buf.getvalue()
    for want in ("{{-1, 1}, {2, 3}, {3, 2}, {5, 1}}", "{true, false, true}", "{6, {-1, 1}}", "23",
                 "{1, {2}}", "{1, 3/2, 7/5, 17/12}", "factorInteger(n)"):
        assert want in text, want


def test_prime_pi_lucy_known_values_and_sieve():
    import random
    known = {10: 4, 10 ** 4: 1229, 10 ** 8: 5761455, 10 ** 9: 50847534, 10 ** 10: 455052511, 10 ** 11: 4118054813}
    for n, v in known.items():
        assert prime_pi(n) == v
    N = 10 ** 7
    sieve = bytearray([1]) * (N + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(N ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(range(i * i, N + 1, i)))
    cum, c = [0] * (N + 1), 0
    for i in range(N + 1):
        c += sieve[i]
        cum[i] = c
    rng = random.Random(7)
    for _ in range(300):
        n = rng.randrange(0, N + 1)
        assert prime_pi(n) == cum[n]
    assert prime_pi(10 ** 12) == 37607912018
    assert prime_pi(10 ** 13) == 346065536839


def test_nth_prime_sieve_and_known_values():
    N = 200000
    sieve = bytearray([1]) * (N + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(N ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(range(i * i, N + 1, i)))
    primes = [i for i in range(N + 1) if sieve[i]]
    for n in list(range(1, 400)) + [1000, 5000, 17000, len(primes)]:
        assert prime(n) == primes[n - 1]
    assert prime(10 ** 7) == 179424673
    assert prime(10 ** 9) == 22801763489
    assert prime(10 ** 10) == 252097800623
    assert prime_pi(prime(123456789)) == 123456789 and prime_pi(prime(123456789) - 1) == 123456788


def test_prime_pi_and_prime_checkpoint_table():
    """pi(n) and prime(n) below 2^32 come from the checkpoint table plus one sieved block (W6-5)."""
    import random
    from sympy import isprime, primepi
    from wolfsymb import numbertheory as nt
    P = lambda n: int(str(nt.prime_pi(n)))
    assert [P(n) for n in range(0, 60)] == [int(primepi(n)) for n in range(0, 60)]
    assert P(2**32 - 1) == 203280221 and P(2**32) == 203280221 and P(10**9) == 50847534
    rng = random.Random(11)
    for _ in range(40):
        n = rng.randrange(2, 3 * 10**6)
        assert P(n) == int(primepi(n))
    for n in [1, 2, 6, 7, 203280221] + [rng.randrange(1, 2 * 10**8) for _ in range(20)]:
        p = int(str(nt.prime(n)))
        assert isprime(p) and P(p) == n and P(p - 1) == n - 1
    assert int(str(nt.prime(203280222))) == 4294967311  # first prime above the table
