# expand

> `expand(e)`  
> distributes products and positive integer powers of sums (over Q(i)).
>
> `expand(e, max_terms=n)`  
> raises `ExpansionBudgetExceeded` instead of producing more than n terms.
>
> `expand(e, modulus=p)`  
> expands over F_p for a word-size prime p.

*Module:* `wolfsymb`

## Details

- Mathematica: `Expand[e]`, `Expand[e, Modulus -> p]`.
- Does not descend into function arguments; denominators that are sums stay atoms, so the numerator is distributed over them (as `Expand` does).
- An expression with nothing to distribute is returned unchanged (the same node).
- The output size is estimated first; with `max_terms` (or `budget=Budget(terms=n)`) the call raises `ExpansionBudgetExceeded`, whose `.partial` is the unexpanded input, before allocating. `budget=Budget(seconds=s)` sets a cooperative time limit.
- `modulus=p`: coefficients are reduced to 0 … p−1 (FLINT `nmod_mpoly`); a denominator divisible by p raises `DivisionByZeroError`, an expression with denominators raises `UnsupportedDomainError` (use `together`). The imaginary unit is not supported modulo p.
- Large sums (≥ 64 terms) are expanded in parallel on `set_threads(n)` threads with byte-identical results.
- Expressions with 128 or more atoms (symbols, calls, radicals) are expanded through term streams: each term stores only its own atoms, so a product over thousands of atoms costs hundreds of bytes per term instead of kilobytes (a 10⁶-term product over 2,000 atoms: 3.8 s and 334 MB). Below 128 atoms the dense FLINT kernels are faster. The result is the same either way. For results larger than memory see `expand_to_file`.

## Examples

### Basic examples

```python
expand((x + y)**3)
```
```text
= x^3 + 3 * x^2 * y + 3 * x * y^2 + y^3
```

```python
expand((x + 1)**2 * (x - 1))
```
```text
= x^3 + x^2 - x - 1
```

### Scope

Gaussian coefficients:


```python
expand((x + I)**2)
```
```text
= x^2 + 2 * I * x - 1
```

Denominators that are sums stay atoms:


```python
expand((x + 1)**2 / (x - 1))
```
```text
= x^2 / (x - 1) + 2 * x / (x - 1) + 1 / (x - 1)
```

Function arguments are not expanded:


```python
expand(sin((x + 1)**2) * (y + 1))
```
```text
= y * sin((x + 1)^2) + sin((x + 1)^2)
```

### Options

Over F_3 (Frobenius):


```python
expand((x + y)**3, modulus=3)
```
```text
= x^3 + y^3
```

```python
# raises: a term budget is enforced before allocation
expand((x + y)**20, max_terms=10)
```
```text
! ExpansionBudgetExceeded: expansion would produce up to 21 terms, above the budget of 10
```

### Properties and relations

expand is idempotent and is_expanded tests for its fixed points:


```python
e = expand((x + 2*y)**4)
expand(e) == e, is_expanded(e)
```
```text
= (True, True)
```

coeff and degree read the expanded form:


```python
coeff((x + y)**5, x**2*y**3), degree((x + y)**5, x)
```
```text
= (10, 5)
```

### Possible issues

```python
# raises: modulo p the expression must be a polynomial
expand(1/(x + 1), modulus=7)
```
```text
! UnsupportedDomainError: expand modulo p: the expression has denominators (use together)
```

### Scripts

```ws
expand((x + 1)^3)
```
```text
x^3 + 3 * x^2 + 3 * x + 1
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `max_terms` | int \| None | `None` | Upper bound on the number of terms the expansion may produce; a larger result raises ExpansionBudgetExceeded before it is built, with the unexpanded input in its partial attribute; None (default) uses budget.terms if a budget gives one, else no limit. |
| `budget` | Budget \| None | `None` | a `Budget` (terms, seconds, nodes) limiting the work; exceeding it raises `BudgetExceeded` with `.partial` |
| `modulus` | int \| None | `None` | Bounded algebraic expansion (catalogue 015); over F_p with ``modulus=p``. Raises ExpansionBudgetExceeded (with ``.partial`` set to the unexpanded input) before allocating more than the term budget. |

## Algorithms and credits

- Representation: expressions are converted to FLINT `fmpq_mpoly` polynomials whose generators are the
  symbols and the non-polynomial atoms in canonical order, plus an extra generator I reduced by
  I² = −1, so FLINT's rational kernels do all the work; a Gaussian polynomial costs nothing extra
  when it is real. FLINT, *Fast Library for Number Theory* (W. Hart, F. Johansson, D. Schultz and contributors), [flintlib.org](https://flintlib.org/doc/).

- Products and powers use FLINT's sparse multivariate arithmetic (`fmpz_mpoly_mul`, which chooses
  between Johnson's heap method and array/dense methods, and `fmpz_mpoly_pow_fps` for powers);
  see [fmpz_mpoly](https://flintlib.org/doc/fmpz_mpoly.html). S. C. Johnson, *Sparse polynomial
  arithmetic*, ACM SIGSAM Bull. 8 (1974), [doi:10.1145/1086837.1086847](https://doi.org/10.1145/1086837.1086847);
  M. Monagan, R. Pearce, *Parallel sparse polynomial multiplication using heaps*, ISSAC 2009,
  [doi:10.1145/1576702.1576735](https://doi.org/10.1145/1576702.1576735).
- FLINT's degree-lexicographic order with the generators in canonical order is WolfSymb's graded
  term order, so the result is built in canonical order without sorting. Sums of at least 64 terms
  are expanded in chunks on `set_threads(n)` worker threads; the output is byte-identical for every
  thread count.
- The output size is estimated (multinomial bound) before allocation, which is how `max_terms` is enforced.

## Related functions

[`together`](together.md) · [`factor`](factor.md) · [`collect`](collect.md) · [`is_expanded`](is_expanded.md) · [`coeff`](coeff.md) · [`Budget`](Budget-class.md) · [`expand_to_file`](expand_to_file.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
