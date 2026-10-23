# gradient

> `gradient(f, [x1, ..., xn])`  
> the list [∂f/∂x₁, …, ∂f/∂xₙ], by reverse-mode differentiation.

*Module:* `wolfsymb`

## Details

- One reverse sweep over the DAG: adjoints are propagated from the root once, so the cost does not grow with the number of variables, and the components share subexpressions.
- Variables must be symbols. Noncommutative products are rejected (use `diff`).
- Mathematica: `Grad[f, {x1, ..., xn}]` or `D[f, {{x1, ..., xn}}]`.

## Examples

### Basic examples

```python
gradient(x * y * sin(x * y), [x, y])
```
```text
= [x * y^2 * cos(x * y) + y * sin(x * y), x^2 * y * cos(x * y) + x * sin(x * y)]
```

```python
gradient(x**2 + y**3 + x*z, [x, y, z])
```
```text
= [2 * x + z, 3 * y^2, x]
```

### Scope

```python
vs = symbols('x1 x2 x3 x4')
gradient(exp(sum(v**2 for v in vs)), vs)[:2]
```
```text
= [2 * x1 * exp(x1^2 + x2^2 + x3^2 + x4^2), 2 * x2 * exp(x1^2 + x2^2 + x3^2 + x4^2)]
```

### Properties and relations

```python
f = x**3 * sin(y)
gradient(f, [x, y]) == [diff(f, x), diff(f, y)]
```
```text
= True
```

### Possible issues

```python
# raises: variables must be symbols
gradient(x * y, [x + 1])
```
```text
! UnsupportedDomainError: gradient: variables must be symbols
```

## Algorithms and credits

- Automatic differentiation (forward and reverse mode, Taylor propagation): A. Griewank,
  A. Walther, *Evaluating Derivatives: Principles and Techniques of Algorithmic Differentiation*,
  2nd ed., SIAM (2008), [doi:10.1137/1.9780898717761](https://doi.org/10.1137/1.9780898717761).

## Related functions

[`diff`](diff.md) · [`jacobian`](jacobian.md) · [`hessian`](hessian.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
