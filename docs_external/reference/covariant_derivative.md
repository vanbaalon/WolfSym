# covariant_derivative

> `covariant_derivative(expr, index)`  
> ∇_index expr for the Levi-Civita connection (Leibniz rule).

*Module:* `wolfsymb.tensor`

## Details

- The derivative index comes first: `covariant_derivative(T(a, b), c)` is ∇_c T_ab, a head ∇T with the slots (c, a, b), the symmetries and identities of T shifted by one, and for the curvature the second Bianchi identity. Repeated derivatives give ∇∇T (outermost index first); they do not commute, and `tensor_reduce` relates the orders through the commutator.
- The metric and the delta are covariantly constant; scalar coefficients are treated as constants.

## Examples

### Basic examples

```python
covariant_derivative(T(a, b), -c)
```
```text
= ∇T(-c, a, b)
```

```python
Rm = riemann_tensor(L, 'Rm')
ric = lambda i, j, k: Rm(k, i, -k, j)
# nabla_c nabla_a R^c_b - nabla_a nabla_c R^c_b is quadratic in the curvature
tensor_reduce(covariant_derivative(covariant_derivative(ric(c, -b, d), -a), -c)
              - covariant_derivative(covariant_derivative(ric(c, -b, d), -c), -a))
```
```text
= -Rm(-a, d0, -d0, d1) * Rm(-b, d2, -d1, -d2) - Rm(-a, d0, -b, d1) * Rm(-d0, d2, -d1, -d2)
```

### Scripts

```ws
L := indexSpace("L", 3)
indices(L, a, b, c)
T := tensorHead("T", {L, L}, symmetric(2))
nabla(T(a, b), -c)
covariantDerivative(T(a, b), -c)
```
```text
∇T(-c, a, b)
∇T(-c, a, b)
```

## Related functions

[`riemann_tensor`](riemann_tensor.md) · [`tensor_reduce`](tensor_reduce.md)

## Guides

[Indexed tensors](guide-tensors.md)
