# riemann

> `riemann(g)`  
> the Riemann tensor as a nested list R[a][b][c][d] = R^a_bcd (first index up).

*Module:* `wolfsymb.script`

## Details

- Convention (Misner-Thorne-Wheeler): R^a_bcd = d_c Gamma^a_db - d_d Gamma^a_cb + Gamma^a_ce Gamma^e_db - Gamma^a_de Gamma^e_cb, so a sphere has positive curvature. It is antisymmetric in c, d. Lower the first index with `lower(g, R, 0)`.

## Examples

### Basic examples

```ws
g := metric({{r^2, 0}, {0, r^2 sin(th)^2}}, {th, ph})
riemann(g)
```
```text
{{{{0, 0}, {0, 0}}, {{0, sin(th)^2}, {-sin(th)^2, 0}}}, {{{0, -1}, {1, 0}}, {{0, 0}, {0, 0}}}}
```

### Scope

```ws
g := metric({{r^2, 0}, {0, r^2 sin(th)^2}}, {th, ph})
R := riemann(g)
part(R, 1, 2, 1, 2)
part(R, 1, 2, 2, 1)
```
```text
sin(th)^2
-sin(th)^2
```

## Related functions

[`ricci`](ricci.md) · [`kretschmann`](kretschmann.md) · [`riemann_tensor`](riemann_tensor.md) · [`lower`](lower.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
