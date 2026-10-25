# factor_terms

> `factor_terms(e)`  
> pulls the rational content and the common monomial out of a sum: 6x² + 4x → 2x(3x + 2).

*Module:* `wolfsymb`

## Details

- Mathematica: `FactorTerms` combined with pulling out common powers (no polynomial factorisation).
- The content is taken over all real and imaginary parts of the coefficients; the common monomial uses the smallest numeric exponent of each base present in every term (bases may be atoms, exponents may be negative or fractional).
- The sign is chosen so that the leading term's coefficient becomes positive.
- Products and powers are processed factor by factor; anything else is returned unchanged.
- Because of ADR-003 a numeric multiple of a sum inside a larger sum is flattened back; see `merge_terms`.

## Examples

### Basic examples

```python
factor_terms(6*x**2 + 4*x)
```
```text
= 2 * x * (3 * x + 2)
```

```python
factor_terms(-6*x**2*y + 4*x*y)
```
```text
= -2 * x * y * (3 * x - 2)
```

### Scope

```python
factor_terms(x/2 + x*y/3)
```
```text
= x * (2 * y + 3) / 6
```

```python
factor_terms(sin(a)**2*x + sin(a)**3)
```
```text
= sin(a)^2 * (x + sin(a))
```

```python
factor_terms(x**Fraction(3, 2) + x**Fraction(1, 2))
```
```text
= sqrt(x) * (x + 1)
```

### Properties and relations

factor also factors the remaining polynomial:


```python
factor_terms(2*x**3 - 2*x), factor(2*x**3 - 2*x)
```
```text
= (2 * x * (x^2 - 1), 2 * x * (x - 1) * (x + 1))
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `budget` | Budget \| None | `None` | a `Budget` (terms, seconds, nodes) limiting the work; exceeding it raises `BudgetExceeded` with `.partial` |

## Related functions

[`factor`](factor.md) · [`collect`](collect.md) · [`merge_terms`](merge_terms.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
