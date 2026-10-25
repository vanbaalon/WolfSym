# poly_info

> `poly_info(e)`  
> degree per variable, total degree, term count, coefficient height and content of a polynomial.
>
> `poly_info(e, vars)`  
> the same with respect to the given variables (other symbols are coefficients).

*Module:* `wolfsymb`

## Details

- Returns a dict with `vars`, `degrees`, `total_degree`, `term_count`, `coefficient_bits` (largest numeric coefficient, bits of numerator and denominator), `content` (rational gcd of the numeric coefficients) and `numeric_coefficients` (False when factors other than the variables occur).
- Without `vars`, the free symbols are used. The input is expanded first (an expanded input is not copied).
- A negative or non-integer power of a variable raises `UnsupportedDomainError`.
- Intended as a cheap feature vector for search strategies (docs_external/search_tools.md).

## Examples

### Basic examples

```python
poly_info((x + 2*y)**3)
```
```text
= {'vars': [x, y], 'degrees': [3, 3], 'total_degree': 3, 'term_count': 4, 'coefficient_bits': 4, 'content': 1, 'numeric_coefficients': True}
```

### Scope

```python
poly_info(a*x**2 + 3, [x])
```
```text
= {'vars': [x], 'degrees': [2], 'total_degree': 2, 'term_count': 2, 'coefficient_bits': 2, 'content': 1, 'numeric_coefficients': False}
```

```python
poly_info(6*x**2 + 4*x)
```
```text
= {'vars': [x], 'degrees': [2], 'total_degree': 2, 'term_count': 2, 'coefficient_bits': 3, 'content': 2, 'numeric_coefficients': True}
```

### Options

```python
poly_info(x**2*y + y, variables=[x])
```
```text
= {'vars': [x], 'degrees': [2], 'total_degree': 2, 'term_count': 2, 'coefficient_bits': 1, 'content': 1, 'numeric_coefficients': False}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `variables` |  | `None` | the variables (None: the free symbols) |

## Related functions

[`degree`](degree.md) · [`coeff`](coeff.md) · [`stats`](stats.md) · [`measure`](measure.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
