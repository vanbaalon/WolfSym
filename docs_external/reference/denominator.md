# denominator

> `denominator(e)`  
> the denominator of the canonical rational form: real, integer coefficients, positive leading coefficient.

*Module:* `wolfsymb`

## Details

- Mathematica: `Denominator[Together[e]]`.
- Equals `fraction(e)[1]`.

## Examples

### Basic examples

```python
denominator(x/2 + 1/y)
```
```text
= 2 * y
```

```python
denominator(1/(x + I))
```
```text
= x^2 + 1
```

### Scope

```python
denominator(x**2 + 1)
```
```text
= 1
```

### Scripts

```ws
denominator(a/b)
```
```text
b
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `budget` | Budget \| None | `None` | Options: budget=None Example: denominator(x/2 + 1/y) = 2 * y More: help('denominator', full=True) |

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

[`numerator`](numerator.md) · [`fraction`](fraction.md) · [`together`](together.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
