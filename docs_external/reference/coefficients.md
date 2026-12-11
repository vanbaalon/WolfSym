# coefficients

> `coefficients(e, v)`  
> {n: coefficient of v^n} of a Laurent polynomial in v.
>
> `coefficients(e, [v1, v2, ...])`  
> {(n1, n2, ...): coefficient} for several generators.

*Module:* `wolfsymb`

## Details

- Mathematica: `CoefficientRules[e, {v1, v2, ...}]`, and `CoefficientList` when the exponents are shifted to start at 0.
- The expression is expanded first. Generators are symbols or atoms such as `log(u)`; everything free of them (other symbols, constants, atoms) goes into the coefficients.
- Exponents are integers and may be negative; zero coefficients are omitted, so `coefficients(0, v)` is `{}`.
- A generator inside another atom, under a non-integer power, or in a denominator that is not a monomial raises `UnsupportedDomainError`.
- Typical use: the terms of a series by powers of the variable and of its logarithm, `coefficients(s.truncate(), [x, log(x)])`.

## Definition

For $e = \sum_{n \in \mathbb{Z}^k} c_n\, v_1^{n_1} \cdots v_k^{n_k}$ with $c_n$ free of the $v_j$: $\operatorname{coefficients}(e, [v_1,\ldots,v_k]) = \{n \mapsto c_n : c_n \neq 0\}$.

## Examples

### Basic examples

```python
coefficients(expand((x + a + 1/x)**2), x)
```
```text
= {-2: 1, -1: 2 * a, 0: a^2 + 2, 1: 2 * a, 2: 1}
```

```python
coefficients(expand((x + y + 1)**2), [x, y])
```
```text
= {(0, 0): 1, (0, 1): 2, (0, 2): 1, (1, 0): 2, (1, 1): 2, (2, 0): 1}
```

### Scope

Powers of a logarithm as a second generator:


```python
coefficients(expand((1 + log(x))**2/x**2 + a*log(x)), [x, log(x)])
```
```text
= {(-2, 0): 1, (-2, 1): 2, (-2, 2): 1, (0, 1): a}
```

```python
coefficients(0, x)
```
```text
= {}
```

### Possible issues

```python
# raises: not a Laurent polynomial in x
coefficients(1/(x + 1), x)
```
```text
! UnsupportedDomainError: coefficients: not a Laurent polynomial in the generators (factor 1 / (x + 1))
```

Apart first to get the polynomial part and the poles:


```python
apart(x**2/(x + 1), x)
```
```text
= x + 1 / (x + 1) - 1
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `normalize` | bool | `False` | normalize=True returns each coefficient as one normalised rational function of the other symbols (together), computed from expr = N/D by expanding N only: much faster when expr has denominators in parameters. |

## Related functions

[`coeff`](coeff.md) · [`degree`](degree.md) · [`collect`](collect.md) · [`series`](series.md) · [`apart`](apart.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
