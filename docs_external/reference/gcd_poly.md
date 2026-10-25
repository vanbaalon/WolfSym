# gcd_poly

> `gcd_poly(f, g)`  
> the monic greatest common divisor of two polynomials over Q, or over Q(i) when a coefficient is non-real.
>
> `gcd_poly(f, g, modulus=p)`  
> the gcd over F_p.

*Module:* `wolfsymb`

## Details

- Mathematica: `PolynomialGCD[f, g]` (Mathematica keeps the integer content; WolfSymb's gcd over a field is monic).
- Monic with respect to the leading term in LEX order of the generators in canonical order.
- Atoms (calls, radicals) are allowed as generators; arguments must be polynomials, else `UnsupportedDomainError`.
- Multivariate inputs are supported.

## Examples

### Basic examples

```python
gcd_poly(x**2 - 1, x**2 + 2*x + 1)
```
```text
= x + 1
```

```python
gcd_poly(x**2*y - y, x*y + y)
```
```text
= x * y + y
```

### Scope

Over Q(i) (modular algorithm):


```python
gcd_poly(x**2 + 1, x**2 + 2*I*x - 1)
```
```text
= x + I
```

```python
gcd_poly(expand((x + I*y)**2*(x - y)), expand((x + I*y)*(x + y)))
```
```text
= x + I * y
```

### Options

```python
gcd_poly(x**2 - 1, x**2 - 3*x + 2, modulus=5)
```
```text
= x + 4
```

### Properties and relations

The gcd divides both arguments:


```python
f, g = expand((x + 1)**2*(x - 2)), expand((x + 1)*(x + 3))
h = gcd_poly(f, g)
together(f/h), together(g/h)
```
```text
= (x^2 - x - 2, x + 3)
```

### Possible issues

The content is not part of a gcd over a field:


```python
gcd_poly(6*x, 4*x)
```
```text
= x
```

```python
# raises: arguments must be polynomials
gcd_poly(1/x, x)
```
```text
! UnsupportedDomainError: gcd_poly: arguments must be polynomials
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `budget` | Budget \| None | `None` | a `Budget` (terms, seconds, nodes) limiting the work; exceeding it raises `BudgetExceeded` with `.partial` |
| `modulus` | int \| None | `None` | Monic polynomial gcd over Q, over Q(i) for non-real coefficients, or over F_p with ``modulus=p`` (catalogue 026). |

## Algorithms and credits

- Representation: expressions are converted to FLINT `fmpq_mpoly` polynomials whose generators are the
  symbols and the non-polynomial atoms in canonical order, plus an extra generator I reduced by
  I² = −1, so FLINT's rational kernels do all the work; a Gaussian polynomial costs nothing extra
  when it is real. FLINT, *Fast Library for Number Theory* (W. Hart, F. Johansson, D. Schultz and contributors), [flintlib.org](https://flintlib.org/doc/).

- **Over Q:** FLINT's `fmpq_mpoly_gcd` (monic result), which selects between Brown's dense modular
  algorithm, Zippel's sparse interpolation and Hensel lifting; see
  [fmpz_mpoly](https://flintlib.org/doc/fmpz_mpoly.html). W. S. Brown (1971),
  [doi:10.1145/321662.321664](https://doi.org/10.1145/321662.321664); R. Zippel (1979),
  [doi:10.1007/3-540-09519-5_73](https://doi.org/10.1007/3-540-09519-5_73).

- **Gaussian gcd** (coefficients in Q(i)): a modular algorithm written for WolfSymb. For primes
  p ≡ 1 (mod 4) just below 2⁶² (`n_nextprime`), with r = √−1 mod p, the inputs are mapped to F_p[x…]
  under both embeddings i → r and i → −r and their gcds are computed with FLINT's `nmod_mpoly_gcd`.
  Primes that lose a leading monomial, or whose two images have different supports, are discarded;
  a larger leading monomial marks an unlucky prime. The Gaussian coefficients are recovered as
  re = (c₊ + c₋)/2, im = (c₊ − c₋)/(2r), combined over primes by the Chinese remainder theorem,
  lifted to Q by rational reconstruction (`fmpq_reconstruct_fmpz`) and accepted after exact trial
  division of both inputs. This is the scheme of modular gcds over number fields with rational
  reconstruction and trial division: M. J. Encarnación, *Computing GCDs of polynomials over algebraic
  number fields*, J. Symbolic Comput. 20 (1995), [doi:10.1006/jsco.1995.1052](https://doi.org/10.1006/jsco.1995.1052);
  W. S. Brown (1971), [doi:10.1145/321662.321664](https://doi.org/10.1145/321662.321664).

- Rational number reconstruction: P. S. Wang, *A p-adic algorithm for univariate partial fractions*,
  SYMSAC 1981, [doi:10.1145/800206.806398](https://doi.org/10.1145/800206.806398); P. S. Wang,
  M. J. T. Guy, J. H. Davenport, *P-adic reconstruction of rational numbers*, ACM SIGSAM Bull. 16
  (1982), [doi:10.1145/1089292.1089293](https://doi.org/10.1145/1089292.1089293). FLINT's
  `fmpq_reconstruct_fmpz` uses the symmetric bounds |n|, d ≤ √(m/2).

- **Modulo p:** FLINT's `nmod_mpoly_gcd`.

## Related functions

[`factor`](factor.md) · [`together`](together.md) · [`cancel`](cancel.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
