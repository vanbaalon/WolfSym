# Metrics in components

Riemannian and Lorentzian geometry from a metric given as a matrix of expressions in coordinates: inverse,
determinant and volume element, Christoffel symbols, the Riemann, Ricci and Einstein tensors, the Ricci and
Kretschmann scalars, the Laplace-Beltrami operator and geodesic equations. Conventions of Misner, Thorne and
Wheeler (a sphere has positive curvature). Components may contain unknown functions such as A(r), so field
equations for an ansatz come out as differential equations for dsolve. For abstract-index computations see the
tensor guide.

## Metrics

- [`Metric`](Metric.md) — a metric with components g (list of rows) in the coordinates coords.
- [`geometry.diag`](geometry.diag.md) — a diagonal matrix (list of rows).

## Tutorial

```python
from wolfsymb import *
from wolfsymb.geometry import Metric, diag
t, r, th, ph, M = symbols("t r th ph M")
f = 1 - 2*M/r
g = Metric(diag(-f, 1/f, r**2, r**2*sin(th)**2), [t, r, th, ph])
g.ricci(), g.kretschmann()          # zero matrix, 48 M^2/r^6
```
