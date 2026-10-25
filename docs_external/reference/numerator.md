# numerator

> `numerator(e)`  
> the numerator of the canonical rational form, with integer coefficients.

*Module:* `wolfsymb`

## Details

- Mathematica: `Numerator[Together[e]]` (up to the placement of the rational content).
- Equals `fraction(e)[0]`: the rational content of the numerator is moved into the denominator so that both have integer coefficients. The numerator may have Gaussian coefficients; the denominator is real.

## Examples

### Basic examples

```python
numerator(x/2 + 1/y)
```
```text
= x * y + 2
```

```python
numerator(1/(x + I))
```
```text
= x - I
```

### Properties and relations

```python
e = x/3 + 1/(2*y)
numerator(e) / denominator(e) == together(e)
```
```text
= False
```

### Scripts

```ws
numerator(a/b)
```
```text
a
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `budget` | Budget \| None | `None` | Options: budget=None Example: numerator(x/2 + 1/y) = x * y + 2 More: help('numerator', full=True) |

## Algorithms and credits

- Representation: expressions are converted to FLINT `fmpq_mpoly` polynomials whose generators are the
  symbols and the non-polynomial atoms in canonical order, plus an extra generator I reduced by
  I² = −1, so FLINT's rational kernels do all the work; a Gaussian polynomial costs nothing extra
  when it is real. FLINT, *Fast Library for Number Theory* (W. Hart, F. Johansson, D. Schultz and contributors), [flintlib.org](https://flintlib.org/doc/).

- Canonicalisation: the denominator D is made real by multiplying numerator and denominator by its
  conjugate; with the numerator split as A + i·B, gcd(A, B, D) is computed over Q with
  `fmpq_mpoly_gcd` and divided out (a monomial denominator only needs the smallest common
  exponents); D is then made primitive with a positive leading coefficient. FLINT's multivariate gcd
  selects between Brown's dense modular algorithm, Zippel's sparse interpolation and Hensel lifting
  (`fmpz_mpoly_gcd_brown`, `_zippel`, `_zippel2`, `_hensel`); see
  [fmpz_mpoly](https://flintlib.org/doc/fmpz_mpoly.html).
- W. S. Brown, *On Euclid's algorithm and the computation of polynomial greatest common divisors*,
  J. ACM 18 (1971), [doi:10.1145/321662.321664](https://doi.org/10.1145/321662.321664);
  R. Zippel, *Probabilistic algorithms for sparse polynomials*, EUROSAM 1979, LNCS 72,
  [doi:10.1007/3-540-09519-5_73](https://doi.org/10.1007/3-540-09519-5_73).
- Sums of many fractions are combined in a balanced tree; polynomial terms are pushed into one
  polynomial and sorted once (adding one term at a time would be quadratic).
- With `modulus=p`: FLINT `nmod_mpoly` arithmetic and `nmod_mpoly_gcd`, denominator monic in LEX order.

## Related functions

[`denominator`](denominator.md) · [`fraction`](fraction.md) · [`together`](together.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
