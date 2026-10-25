# christoffel

> `christoffel(g)`  
> the Christoffel symbols as a nested list G[a][b][c] = Gamma^a_bc.

*Module:* `wolfsymb.script`

## Details

- Levi-Civita connection of g: Gamma^a_bc = 1/2 g^ad (d_b g_dc + d_c g_db - d_d g_bc). The first index is the upper one, the other two the (symmetric) lower pair. Index values count from 0 in the order of the coordinates given to `metric`. Mathematica has no built-in.

## Examples

### Basic examples

```ws
g := metric({{r^2, 0}, {0, r^2 sin(th)^2}}, {th, ph})
christoffel(g)
```
```text
{{{0, 0}, {0, -cos(th) * sin(th)}}, {{0, cos(th) / sin(th)}, {cos(th) / sin(th), 0}}}
```

### Scope

```ws
g := metric({{r^2, 0}, {0, r^2 sin(th)^2}}, {th, ph})
G := christoffel(g)
part(G, 1, 2, 2)
check(part(G, 2, 1, 2) = cos(th)/sin(th))
```
```text
-cos(th) * sin(th)
  ✓ check(part(G, 2, 1, 2) = cos(th)/sin(th))
```

## Related functions

[`riemann`](riemann.md) · [`geodesics`](geodesics.md) · [`Metric`](Metric.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
