# factor_integer

> `factor_integer(n)`  
> list of (prime, exponent) pairs of an integer or rational.

*Module:* `wolfsymb`

## Details

- Uses FLINT fmpz_factor (trial division, Pollard rho, quadratic sieve). Matches Mathematica: a negative n starts with (-1, 1); 0 gives [(0, 1)]; 1 gives []; a rational p/q gives negative exponents for the primes of q, merged in increasing prime order.
- Exact integers (int, Fraction, exact number expressions) are evaluated. A symbolic argument that may still be an integer returns the unevaluated call. A float raises E_EXACTNESS, a non-integer or out-of-domain argument E_UNSUPPORTED_DOMAIN, an undefined value E_UNDEFINED.

## Examples

### Basic examples

```python
factor_integer(360)
```
```text
= [(2, 3), (3, 2), (5, 1)]
```

```python
factor_integer(Fraction(-3, 4))
```
```text
= [(-1, 1), (2, -2), (3, 1)]
```

```python
factor_integer(2**200 + 1)
```
```text
= [(257, 1), (1601, 1), (25601, 1), (82471201, 1), (4278255361, 1), (432363203127002885506543172618401, 1)]
```

```python
factor_integer(n)
```
```text
= factorInteger(n)
```

```ws
factorInteger(-360)
```
```text
{{-1, 1}, {2, 3}, {3, 2}, {5, 1}}
```

## Returns

list of (prime, exponent) tuples

## Errors

- `E_EXACTNESS`: a float or ball was given
- `E_UNSUPPORTED_DOMAIN`: the argument is outside the function's domain

## Related functions

[`prime_q`](prime_q.md) · [`divisors`](divisors.md) · [`euler_phi`](euler_phi.md)

## Guides

[Integers and number theory](guide-number-theory.md)
