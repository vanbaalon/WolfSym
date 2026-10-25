# cancel

> `cancel(e)`  
> the same canonical rational form as `together(e)`.
>
> `cancel(e, modulus=p)`  
> over F_p.

*Module:* `wolfsymb`

## Details

- Mathematica: `Cancel[e]`. In WolfSymb `cancel` and `together` are one operation: the canonical form is already a single fraction with coprime numerator and denominator.
- Both names exist for familiarity and as separate moves in the simplification search.

## Examples

### Basic examples

```python
cancel((x**2 - 1)/(x - 1))
```
```text
= x + 1
```

```python
cancel((x**2 + 2*I*x - 1)/(x + I))
```
```text
= x + I
```

### Options

```python
cancel((x**2 + 1)/(x + 1))
```
```text
= (x^2 + 1) / (x + 1)
```

```python
cancel((x**2 + 1)/(x + 1), modulus=2)
```
```text
= x + 1
```

### Properties and relations

```python
e = 1/x + 1/(x + 1)
cancel(e) == together(e)
```
```text
= True
```

### Scripts

```ws
cancel((x^2 - 1)/(x - 1))
```
```text
x + 1
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `budget` | Budget \| None | `None` | a `Budget` (terms, seconds, nodes) limiting the work; exceeding it raises `BudgetExceeded` with `.partial` |
| `modulus` | int \| None | `None` | a prime p: compute over F_p (None: over Q or Q(i)) |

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

[`together`](together.md) · [`fraction`](fraction.md) · [`factor`](factor.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
