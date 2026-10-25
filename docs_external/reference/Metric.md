# Metric

> `Metric(g, coords)`  
> a metric with components g (list of rows) in the coordinates coords.
>
> `m.christoffel(), m.riemann(), m.ricci(), m.ricci_scalar(), m.einstein()`  
> Γ^a_bc, R^a_bcd, R_ab, R and G_ab as nested lists.
>
> `m.kretschmann(), m.riemann_lower()`  
> R_abcd R^abcd and R_abcd.
>
> `m.inverse(), m.det(), m.sqrt_det()`  
> g^ab, det g and sqrt|det g| (positive root, factor by factor).
>
> `m.laplacian(f), m.geodesic_equations([x1(s), ...])`  
> the Laplace-Beltrami operator and the geodesic equations.

*Module:* `wolfsymb.geometry`

## Details

- Conventions: Γ^a_bc = ½ g^ad (∂_b g_dc + ∂_c g_db − ∂_d g_bc), R^a_bcd = ∂_c Γ^a_db − ∂_d Γ^a_cb + Γ^a_ce Γ^e_db − Γ^a_de Γ^e_cb, R_bd = R^a_bad, G_ab = R_ab − R g_ab/2.
- Results are cached; components are simplified with together and, when sin or cos occur, the trigonometric simplifier.
- sqrt_det takes squared factors out of the square root (sin(th)^2 gives sin(th)), assuming the factors are positive.
- The Laplacian is computed as g^ab (∂_a∂_b f − Γ^c_ab ∂_c f), without square roots.

## Examples

### Basic examples

```python
g.ricci_scalar()
```
```text
= 0
```

```python
g.kretschmann()
```
```text
= 48 * M^2 / r^6
```

```python
g.christoffel()[1][0][0]
```
```text
= (M * r - 2 * M^2) / r^3
```

### Scope

```python
# the general static spherically symmetric metric
A, B = function('A', 1), function('B', 1)
Metric(diag(-A(r), B(r), r**2, r**2*sin(th)**2), [t, r, th, ph]).einstein()[0][0]
```
```text
= (r * A(r) * diff[r](B(r)) + A(r) * B(r)^2 - A(r) * B(r)) / (r^2 * B(r)^2)
```

```python
Metric(diag(a**2, a**2*sin(th)**2), [th, ph]).laplacian(cos(th))
```
```text
= -2 * cos(th) / a^2
```

### Applications

```python
# vacuum Einstein equations for an ansatz, solved by dsolve
B = function('B', 1)
G = Metric(diag(-A(r), B(r), r**2, r**2*sin(th)**2), [t, r, th, ph]).einstein()
dsolve(numerator(G[0][0]), B(r))
```
```text
= -r / (C1 - r)
```

### Scripts

```ws
g := metric({{1, 0}, {0, sin(th)^2}}, {th, ph})
ricciScalar(g)
kretschmann(g)
```
```text
2
4
```

## Related functions

[`geometry.diag`](geometry.diag.md) · [`dsolve`](dsolve.md) · [`euler_lagrange`](euler_lagrange.md)

## Guides

[Metrics in components](guide-geometry.md)
