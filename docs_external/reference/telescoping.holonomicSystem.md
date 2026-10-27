# telescoping.holonomicSystem

> `telescoping.holonomicSystem(f, x, t)`  
> (F, A, B): a vector F with F[0] = f, ∂ₓF = A F, ∂ₜF = B F, or None.

*Module:* `wolfsymb.telescoping`

## Details

- Accepted: a hyperexponential factor times Bessel J, Y, I, K, Airy, complete elliptic K, E, legendreP, legendreQ, sin, cos, sinh, cosh or 0F1, 1F1, 2F1 functions of rational arguments (integer powers up to 3). Each special factor contributes the vector (g(u), g′(u)) of its second-order ODE; products are Kronecker sums. The matrices A, B have entries rational in x, t and the parameters.

## Examples

### Basic examples

```python
holonomicSystem(exp(-t*x)*besselJ(0, x), x, t)
```
```text
= ([besselJ(0, x) * exp(-t * x), -besselJ(1, x) * exp(-t * x)], [[-t, 1], [-1, (-t * x - 1) / x]], [[-x, 0], [0, -x]])
```

## Related functions

[`telescoping.holonomicTelescoping`](telescoping.holonomicTelescoping.md) · [`telescoping.holonomicODE`](telescoping.holonomicODE.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)
