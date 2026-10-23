# hessian

> `hessian(f, [x1, ..., xn])`  
> the symmetric matrix of second derivatives ∂²f/∂xᵢ∂xⱼ.

*Module:* `wolfsymb`

## Details

- Reverse mode over the gradient: row i is the gradient of ∂f/∂xᵢ with respect to xᵢ, …, xₙ; the lower triangle is filled by symmetry.
- Mathematica: `D[f, {{x1, ..., xn}, 2}]`.

## Examples

### Basic examples

```python
hessian(x**3 * y**2, [x, y])
```
```text
= [[6 * x * y^2, 6 * x^2 * y], [6 * x^2 * y, 2 * x^3]]
```

```python
hessian(exp(x * y), [x, y])
```
```text
= [[y^2 * exp(x * y), x * y * exp(x * y) + exp(x * y)], [x * y * exp(x * y) + exp(x * y), x^2 * exp(x * y)]]
```

### Properties and relations

```python
H = hessian(sin(x * y * z), [x, y, z])
H[0][2] == H[2][0] == diff(diff(sin(x * y * z), x), z)
```
```text
= True
```

## Algorithms and credits

- Automatic differentiation (forward and reverse mode, Taylor propagation): A. Griewank,
  A. Walther, *Evaluating Derivatives: Principles and Techniques of Algorithmic Differentiation*,
  2nd ed., SIAM (2008), [doi:10.1137/1.9780898717761](https://doi.org/10.1137/1.9780898717761).

## Related functions

[`gradient`](gradient.md) · [`jacobian`](jacobian.md) · [`diff`](diff.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
