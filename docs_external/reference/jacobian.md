# jacobian

> `jacobian([f1, ..., fm], [x1, ..., xn])`  
> the m × n matrix ∂fᵢ/∂xⱼ (rows for functions, columns for variables).

*Module:* `wolfsymb`

## Details

- Forward mode per row, sharing one traversal of the row's expression between its variables; entries for variables that do not occur are 0 without differentiation.
- Matrices with at least 10⁵ entries are split over the worker threads (`set_threads`); the result does not depend on the thread count.
- Mathematica: `D[{f1, ..., fm}, {{x1, ..., xn}}]`.

## Examples

### Basic examples

```python
jacobian([x * y, x + y**2], [x, y])
```
```text
= [[y, x], [1, 2 * y]]
```

```python
jacobian([x * cos(y), x * sin(y)], [x, y])
```
```text
= [[cos(y), -x * sin(y)], [sin(y), x * cos(y)]]
```

### Applications

Determinant of the polar-coordinate Jacobian:


```python
J = jacobian([x * cos(y), x * sin(y)], [x, y])
expand(J[0][0] * J[1][1] - J[0][1] * J[1][0])
```
```text
= x * cos(y)^2 + x * sin(y)^2
```

## Algorithms and credits

- Automatic differentiation (forward and reverse mode, Taylor propagation): A. Griewank,
  A. Walther, *Evaluating Derivatives: Principles and Techniques of Algorithmic Differentiation*,
  2nd ed., SIAM (2008), [doi:10.1137/1.9780898717761](https://doi.org/10.1137/1.9780898717761).

## Related functions

[`gradient`](gradient.md) · [`hessian`](hessian.md) · [`diff`](diff.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
