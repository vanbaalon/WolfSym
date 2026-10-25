# together

> `together(e)`  
> the canonical rational form: one fraction, numerator and denominator coprime over Q(i).
>
> `together(e, modulus=p)`  
> the canonical form over F_p (monic denominator).

*Module:* `wolfsymb`

## Details

- Mathematica: `Together[e]` (and `Cancel[e]`: both give the same form here).
- Non-rational atoms (calls, radicals, symbolic powers) are independent indeterminates.
- The form is (A + i·B)/D with A, B, D polynomials over Q, gcd(A, B, D) = 1, and D real, primitive, with integer coefficients and a positive leading coefficient. It is unique: two rational functions are equal exactly when their canonical forms are identical.
- When D = 1 the numerator keeps its rational coefficients (`x/2 + y/3` is already canonical); use `fraction` for an integer numerator.
- `modulus=p`: over F_p with FLINT `nmod_mpoly`; the denominator is monic; a denominator divisible by p raises `DivisionByZeroError`; I is not supported.
- `budget=Budget(seconds=s)` sets a cooperative time limit.

## Definition

For $f = P/Q$ with $P, Q \in \mathbb{Q}(i)[x_1,\ldots]$: $\operatorname{together}(f) = (A + iB)/D$ with $A, B, D \in \mathbb{Q}[x_1,\ldots]$, $\gcd(A,B,D)=1$, $D$ primitive in $\mathbb{Z}[x_1,\ldots]$ with positive leading coefficient.

## Examples

### Basic examples

```python
together(1/x + 1/y)
```
```text
= (x + y) / (x * y)
```

```python
together((x**2 - 1)/(x - 1))
```
```text
= x + 1
```

### Scope

The denominator is made real:


```python
together(1/(x + I))
```
```text
= (x - I) / (x^2 + 1)
```

Atoms are indeterminates:


```python
together(sin(x)/x + 1/(x*sin(x)))
```
```text
= (sin(x)^2 + 1) / (x * sin(x))
```

Radicals are reduced by L0 first:


```python
together(sqrt(2)/x + 1/(sqrt(2)*x))
```
```text
= 3 * sqrt(2) / (2 * x)
```

### Options

```python
together(x/2 + 1, modulus=7)
```
```text
= 4 * x + 1
```

```python
together(1/x + 1/y, modulus=7)
```
```text
= (x + y) / (x * y)
```

### Properties and relations

cancel is the same operation:


```python
together(1/(x + I) + 1/(x - I)) == cancel(1/(x + I) + 1/(x - I))
```
```text
= True
```

numerator and denominator of the canonical form with integer coefficients:


```python
fraction(x/2 + 1/y)
```
```text
= (x * y + 2, 2 * y)
```

### Possible issues

Identities between atoms are not used (sin^2 + cos^2 stays):


```python
together(sin(x)**2 + cos(x)**2 - 1)
```
```text
= cos(x)^2 + sin(x)^2 - 1
```

```python
# raises: the denominator 3 vanishes modulo 3
together(x/3, modulus=3)
```
```text
! DivisionByZeroError: modular arithmetic: denominator divisible by the modulus
```

### Scripts

```ws
together(1/x + 1/y)
```
```text
(x + y) / (x * y)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `budget` | Budget \| None | `None` | a `Budget` (terms, seconds, nodes) limiting the work; exceeding it raises `BudgetExceeded` with `.partial` |
| `modulus` | int \| None | `None` | Canonical rational form: coprime numerator and denominator over Q(i) (V1 §5.6); over F_p with ``modulus=p`` (monic denominator). |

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

[`cancel`](cancel.md) · [`fraction`](fraction.md) · [`numerator`](numerator.md) · [`denominator`](denominator.md) · [`factor`](factor.md) · [`apart`](apart.md) · [`equivalent`](equivalent.md) · [`is_together`](is_together.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
