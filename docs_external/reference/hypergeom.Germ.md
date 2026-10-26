# hypergeom.Germ

> `Germ`  
> a certified germ: spec, system, point, jet, value, path, sheet, digits, trust, explain(), as_result(), continue_along(path).

*Module:* `wolfsymb.hypergeom`

## Details

- Equality: same function, same point, same sheet (the path class); values are not compared.
- `as_result()` gives a HyperResult (value, trust, plan with explain(), sheet, path).

## Examples

### Basic examples

```python
g = hyper_germ(F, at=-1, digits=25)
g.value, g.derivative(1)
```
```text
= (CBall([0.69314718055994530941723212145818 +/- 1.55e-32] + [+/- 1.55e-32]*I), CBall([0.19314718055994530941723212145818 +/- 1.48e-32] + [+/- 1.48e-32]*I))
```

```python
g.as_result().plan.explain()
```
```text
= 1. root: the series at 0 = the exponent-0 element of the Frobenius basis at 0 (Frobenius basis at 0: t^(-1), t^(0); t = z - 0; principal t^mu and log t (arg t in (-pi, pi]) where the basis meets the path), evaluated at z = -2047/4096 with a certified tail bound
2. certified Taylor transport of the jet along -2047/4096 -> -1 (coefficient recurrence, majorant tail bounds, steps inside the disks of convergence)
3. working precision 132 bits, 2 Taylor steps, up to 230 terms; 25 digits requested
precision: 25 digits requested (Arb escalates the working precision until the ball is that accurate)
```

## Related functions

[`hypergeom.hyper_germ`](hypergeom.hyper_germ.md)

## Guides

[Hypergeometric continuation, monodromy and asymptotics](guide-hypergeometric-continuation.md)
