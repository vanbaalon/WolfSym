# Integers and number theory

Exact integer functions on FLINT: factorisation, primality, arithmetic functions, Jacobi and Kronecker symbols, modular arithmetic, digits and continued fractions. Integers of any size; symbolic input stays unevaluated, invalid input raises a coded error.

## Primes and factoring

- [`factor_integer`](factor_integer.md) — list of (prime, exponent) pairs of an integer or rational.
- [`prime_q`](prime_q.md) — True when |n| is prime.
- [`next_prime`](next_prime.md) — the k-th prime above n (below for negative k).
- [`prime`](prime.md) — the n-th prime, 1-based.
- [`prime_pi`](prime_pi.md) — the number of primes at most x.

## Arithmetic functions

- [`divisors`](divisors.md) — the positive divisors of |n| in increasing order.
- [`divisor_sigma`](divisor_sigma.md) — the sum of the k-th powers of the divisors of |n|.
- [`euler_phi`](euler_phi.md) — Euler's totient of |n|.
- [`moebius_mu`](moebius_mu.md) — the Moebius function of |n|.
- [`jacobi_symbol`](jacobi_symbol.md) — the Jacobi symbol (n/m), m odd and positive.
- [`kronecker_symbol`](kronecker_symbol.md) — the Kronecker symbol (n/m) for any integers.

## Modular arithmetic

- [`power_mod`](power_mod.md) — a^b mod m, m positive; negative b uses the inverse.
- [`chinese_remainder`](chinese_remainder.md) — the smallest non-negative solution of the congruences.
- [`extended_gcd`](extended_gcd.md) — (g, coefficients) with g = gcd = sum of coefficient*argument.

## Digits and continued fractions

- [`integer_digits`](integer_digits.md) — the digits of |n|, most significant first.
- [`continued_fraction`](continued_fraction.md) — the continued fraction terms of x.
- [`from_continued_fraction`](from_continued_fraction.md) — the exact value of a (periodic) continued fraction.
- [`convergents`](convergents.md) — the convergents of a continued fraction, rational or quadratic irrational.

## Integer lattices

- [`lattice_reduce`](lattice_reduce.md) — FLINT LLL reduction of an integer row lattice.

## Tutorial

Number theory enters physics through commensurability and modular structure: when are two frequencies in
resonance, which rational winding number approximates an irrational one, which primes divide a degeneracy. Every
function here is exact and works for integers of any size.

```python
from wolfsymb import *
convergents((1 + sqrt(5))/2, 6)       # 1, 2, 3/2, 5/3, 8/5, 13/8: rational winding numbers approaching the golden mean
continued_fraction(sqrt(3), 6)        # [1, 1, 2, 1, 2, 1]: the pattern is periodic, [1, [1, 2]]
factor_integer(2**32 + 1)             # [(641, 1), (6700417, 1)]
integer_digits(2024, base=2)          # the occupation pattern of 11 bits
```

See also: [Algebraic numbers and root objects](guide-algebraic-numbers.md) (the continued fractions of quadratic
irrationals are periodic exactly because they are algebraic of degree 2) and
[Recurrences and generating functions](guide-recurrences.md).
