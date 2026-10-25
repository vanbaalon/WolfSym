# collect

> `collect(e, v)`  
> groups the expanded expression by powers of v, like Mathematica's `Collect[e, v]`.
>
> `collect(e, [v1, v2, ...])`  
> collects nested in the order of the variables.
>
> `collect(e, vars, coeff_transform=op)`  
> applies an operation to every coefficient.

*Module:* `wolfsymb`

## Details

- Mathematica: `Collect[e, {v1, v2}]`, `Collect[e, v, h]` (here h is named: `"together"`, `"cancel"`, `"factor"`, `"expand"` or `"factor_terms"`).
- The expression is expanded first; `v` may be any atom (e.g. `sin(x)`), matched as a base with any exponent.
- Groups are ordered by exponent; a missing transform leaves coefficients as sums.
- `budget=Budget(seconds=s)` sets a cooperative time limit.

## Examples

### Basic examples

```python
collect(a*x**2 + b*x**2 + a*x + x*y, x)
```
```text
= x^2 * (a + b) + x * (a + y)
```

```python
collect(expand((1 + a*x + b*y)**2), [x, y])
```
```text
= a^2 * x^2 + b^2 * y^2 + 2 * b * y + x * (2 * a * b * y + 2 * a) + 1
```

### Scope

```python
collect(a*sin(x) + b*sin(x) + a, sin(x))
```
```text
= sin(x) * (a + b) + a
```

```python
collect(a*x*y + b*x*y + a*x + b*y, [x, y])
```
```text
= b * y + x * (y * (a + b) + a)
```

### Options

```python
collect((1/(1 + a) + 1/(1 - a))*x + x**2, x, coeff_transform='together')
```
```text
= x^2 - 2 * x / (a^2 - 1)
```

```python
collect(a**2*x**2 - x**2 + a*x, x, coeff_transform='factor')
```
```text
= x^2 * (a - 1) * (a + 1) + a * x
```

### Properties and relations

```python
e = collect(expand((x + a)**3), x)
expand(e) == expand((x + a)**3), is_collected(e, x)
```
```text
= (True, True)
```

### Possible issues

```python
# raises: coeff_transform must be a named operation
collect(x*a, x, coeff_transform='simplify')
```
```text
! ValueError: coeff_transform must be one of ['cancel', 'expand', 'factor', 'factor_terms', 'together']
```

### Scripts

```ws
collect(expand((x + y)^2) + x, x)
```
```text
x^2 + x * (2 * y + 1) + y^2
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `coeff_transform` | str \| None | `None` | Collect in the variables (nested in their order), like Mathematica's Collect; ``coeff_transform`` names an operation applied to coefficients: "together", "cancel", "factor", "expand" or "factor_terms". |
| `budget` | Budget \| None | `None` | a `Budget` (terms, seconds, nodes) limiting the work; exceeding it raises `BudgetExceeded` with `.partial` |

## Related functions

[`coeff`](coeff.md) · [`expand`](expand.md) · [`apart`](apart.md) · [`factor_terms`](factor_terms.md) · [`is_collected`](is_collected.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
