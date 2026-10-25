# laplacian

> `laplacian(g, f)`  
> the Laplace-Beltrami operator of g applied to the scalar function f.

*Module:* `wolfsymb.script`

## Details

- Computed as g^ab (d_a d_b f - Gamma^c_ab d_c f), without square roots, so the result is a rational or trigonometric expression.

## Examples

### Basic examples

```ws
g := metric({{r^2, 0}, {0, r^2 sin(th)^2}}, {th, ph})
laplacian(g, cos(th))
```
```text
-2 * cos(th) / r^2
```

### Scope

```ws
laplacian(metric(diag(1, r^2), {r, ph}), r^2)
laplacian(metric(diag(1, 1), {x, y}), x^2 + y^2)
```
```text
4
4
```

## Related functions

[`sqrtDet`](sqrtDet.md) · [`christoffel`](christoffel.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
