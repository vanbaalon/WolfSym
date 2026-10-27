# factor

> `factor(e)`  
> factorisation over Q (over Q(i) when a coefficient is non-real); rational functions factor numerator and denominator.
>
> `factor(e, gaussian=True)`  
> factorisation over the Gaussian rationals Q(i), like Mathematica's `Factor[e, GaussianIntegers -> True]`.
>
> `factor(e, modulus=p)`  
> factorisation over F_p, like `Factor[e, Modulus -> p]`.

*Module:* `wolfsymb`

## Details

- Mathematica: `Factor[e]`, `Factor[e, GaussianIntegers -> True]`, `Factor[e, Modulus -> p]`.
- The input is first put in canonical rational form; non-rational atoms are indeterminates (`sin(x)^2 − 1` factors).
- Over Q: integer factors with content 1 and a positive leading coefficient, times a rational constant.
- Over Q(i): monic irreducible factors times a Gaussian constant (the leading coefficient), e.g. `x^2 + 1 → (x − I)(x + I)`. Each factor is certified irreducible by its norm. With non-real coefficients and `gaussian=False`, the (real) denominator is factored over Q.
- Only Q(i) is available as an extension: `x^2 − 2` is irreducible.
- `modulus=p`: word-size prime p; coefficients in 0 … p−1; I is not supported.
- `budget=Budget(seconds=s)` sets a cooperative time limit; one large FLINT factorisation is not interrupted.

## Examples

### Basic examples

```python
factor(x**4 - 1)
```
```text
= (x^2 + 1) * (x - 1) * (x + 1)
```

```python
factor(6*x**2 - 6)
```
```text
= 6 * (x - 1) * (x + 1)
```

```python
factor(x**4 + 4)
```
```text
= (x^2 - 2 * x + 2) * (x^2 + 2 * x + 2)
```

### Scope

Multivariate, with multiplicities:


```python
factor(x**2*y**2 + 2*x*y**2 + y**2 - x**2 - 2*x - 1)
```
```text
= (x + 1)^2 * (y - 1) * (y + 1)
```

Rational functions:


```python
factor((x**2 - y**2)/(x**3 - 1))
```
```text
= (x - y) * (x + y) / ((x^2 + x + 1) * (x - 1))
```

Non-real coefficients switch to Q(i):


```python
factor(x**2 + 2*I*x - 1)
```
```text
= (x + I)^2
```

Atoms are indeterminates:


```python
factor(sin(x)**2 - 1)
```
```text
= (sin(x) - 1) * (sin(x) + 1)
```

### Options

```python
factor(x**4 - 1, gaussian=True)
```
```text
= (x - 1) * (x - I) * (x + I) * (x + 1)
```

```python
factor(x**2 + y**2, gaussian=True)
```
```text
= (x - I * y) * (x + I * y)
```

```python
factor(4*x**2 + 4, gaussian=True)
```
```text
= 4 * (x - I) * (x + I)
```

```python
factor(x**2 + 1, modulus=5)
```
```text
= (x + 2) * (x + 3)
```

```python
factor(x**4 + 1, extension=parse('sqrt(2)'))
```
```text
= (x^2 - sqrt(2) * x + 1) * (x^2 + sqrt(2) * x + 1)
```

### Properties and relations

expand undoes factor:


```python
e = (x**3 - y**3)*(x + 2)
expand(factor(e)) == expand(e)
```
```text
= True
```

is_factored tests for the fixed points:


```python
is_factored(factor(x**6 - 1))
```
```text
= True
```

### Possible issues

Irreducible over Q and over Q(i) (roots ±(1 − i)/√2 are not Gaussian):


```python
factor(x**2 + I)
```
```text
= x^2 + I
```

```python
factor(x**2 - 2)
```
```text
= x^2 - 2
```

```python
# raises: the modulus must be prime
factor(x**2 + 1, modulus=4)
```
```text
! UnsupportedDomainError: modulus must be a word-size prime
```

### Scripts

```ws
factor(x^2 - 1)
```
```text
(x - 1) * (x + 1)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `gaussian` | bool | `False` | Factorisation (catalogue 017): over Q for real coefficients, over Q(i) when a coefficient is non-real or ``gaussian=True`` (like Mathematica's ``Factor[e, GaussianIntegers -> True]``); over F_p with ``modulus=p``; over a number field with ``extension=`` an algebraic number or list of them (wolfsymb.numberfield, Trager). |
| `budget` | Budget \| None | `None` | a `Budget` (terms, seconds, nodes) limiting the work; exceeding it raises `BudgetExceeded` with `.partial` |
| `modulus` | int \| None | `None` | Factorisation (catalogue 017): over Q for real coefficients, over Q(i) when a coefficient is non-real or ``gaussian=True`` (like Mathematica's ``Factor[e, GaussianIntegers -> True]``); over F_p with ``modulus=p``; over a number field with ``extension=`` an algebraic number or list of them (wolfsymb.numberfield, Trager). |
| `extension` |  | `None` | Factorisation (catalogue 017): over Q for real coefficients, over Q(i) when a coefficient is non-real or ``gaussian=True`` (like Mathematica's ``Factor[e, GaussianIntegers -> True]``); over F_p with ``modulus=p``; over a number field with ``extension=`` an algebraic number or list of them (wolfsymb.numberfield, Trager). |

## Algorithms and credits

- Representation: expressions are converted to FLINT `fmpq_mpoly` polynomials whose generators are the
  symbols and the non-polynomial atoms in canonical order, plus an extra generator I reduced by
  I² = −1, so FLINT's rational kernels do all the work; a Gaussian polynomial costs nothing extra
  when it is real. FLINT, *Fast Library for Number Theory* (W. Hart, F. Johansson, D. Schultz and contributors), [flintlib.org](https://flintlib.org/doc/).

- **Over Q:** FLINT's `fmpq_mpoly_factor` (then `fmpq_mpoly_factor_make_integral`); each factor is
  normalised to content 1 and a positive leading coefficient. A product given as a product is factored one
  given factor at a time (in the variables of the whole expression) and the irreducible factors are merged:
  by uniqueness of the factorisation this is the factorisation of the expanded product, without expanding it. FLINT factors the squarefree parts
  and selects between Wang's EEZ algorithm, Zippel-style sparse lifting and Zassenhaus' method
  (`fmpz_mpoly_factor_wang`, `_zippel`, `_zassenhaus`); see
  [fmpz_mpoly_factor](https://flintlib.org/doc/fmpz_mpoly_factor.html). P. S. Wang, *An improved
  multivariate polynomial factoring algorithm*, Math. Comp. 32 (1978),
  [doi:10.1090/S0025-5718-1978-0568284-3](https://doi.org/10.1090/S0025-5718-1978-0568284-3);
  H. Zassenhaus, *On Hensel factorization I*, J. Number Theory 1 (1969),
  [doi:10.1016/0022-314X(69)90047-X](https://doi.org/10.1016/0022-314X(69)90047-X).
- **Over Q(i):** Trager's norm method. The content in the first variable is factored recursively;
  for the primitive part f, shifts x → x − s·i (s = 0, ±1, ±2, ±3, 5, …) are tried until the norm
  N = f·f̄ (a polynomial over Q) factors into distinct irreducibles N_k over Q (FLINT); each
  factor is h_k = gcd(f, N_k) over Q(i) (Gaussian gcd below), certified irreducible because its norm is
  a constant multiple of N_k, with its multiplicity found by repeated exact division. B. M. Trager,
  *Algebraic factoring and rational function integration*, SYMSAC 1976,
  [doi:10.1145/800205.806338](https://doi.org/10.1145/800205.806338).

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

- **Modulo p:** FLINT's `nmod_mpoly_factor` (same family of algorithms over F_p);
  see [nmod_mpoly_factor](https://flintlib.org/doc/nmod_mpoly_factor.html).

## Related functions

[`factor_terms`](factor_terms.md) · [`gcd_poly`](gcd_poly.md) · [`together`](together.md) · [`expand`](expand.md) · [`apart`](apart.md) · [`is_factored`](is_factored.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
