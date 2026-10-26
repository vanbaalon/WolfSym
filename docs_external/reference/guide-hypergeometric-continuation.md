# Hypergeometric continuation, monodromy and asymptotics

The branch of a hypergeometric value is part of the value. A germ is (ODE, point, certified jet, path class):
`hyper_germ` gives the principal germ (Mathematica's branch: continuous from below on the cut of q+1Fq),
`hyper_continue` carries it along an exact polygonal path by certified Taylor steps (NumGfun design: the
coefficient recurrence of the ODE, rigorous majorant tail bounds, steps inside the disks of convergence,
precision escalation) and records the path's homotopy class, so germs at the same point on different sheets
are different objects. Local Frobenius bases with logarithms at regular singular points give connection and
monodromy matrices; the 2F1 transformation graph (Euler, Pfaff, 1−z, 1/z, 1/(1−z), 1−1/z) carries Gamma
coefficients and branch actions; asymptotic expansions state their sector, constants and remainder bound
(certified, or explicitly heuristic). Gates: one loop of 2F1(1,1;2;z) around z = 1 changes the value by
−2πi/z0 to 90 digits; above/below the cut give conjugate values; remote 2F1 values agree with Arb to 80 digits.

## Germs and paths

- [`hypergeom.hyper_germ`](hypergeom.hyper_germ.md) — the principal germ of the hypergeometric function F at the exact point z0: the certified jet (F, F', …), its path from the root and its sheet.
- [`hypergeom.hyper_continue`](hypergeom.hyper_continue.md) — the germ continued along an exact ContinuationPath starting at its point; the sheet records the path class (germs at the same point with non-homotopic paths are unequal).
- [`hypergeom.Germ`](hypergeom.Germ.md) — a certified germ: spec, system, point, jet, value, path, sheet, digits, trust, explain(), as_result(), continue_along(path).
- [`hypergeom.ContinuationPath`](hypergeom.ContinuationPath.md) — an exact polygonal path (Gaussian rational waypoints).

## Connection and monodromy

- [`hypergeom.hyper_connection_matrix`](hypergeom.hyper_connection_matrix.md) — the certified matrix expressing the local basis at from_ in the local basis at to (Frobenius bases at singular points, jets at ordinary points).
- [`hypergeom.hyper_monodromy`](hypergeom.hyper_monodromy.md) — the monodromy matrix of a loop around 0, 1 or 'infinity' (positive orientation), in jets at the base point or in the local Frobenius basis (basis='local').

## General linear ODEs

- [`hypergeom.LinearODE`](hypergeom.LinearODE.md) — the operator Σ p_k(z) D^k with exact polynomial coefficients (coefficient lists or polynomials with variable=).
- [`hypergeom.LocalBasis`](hypergeom.LocalBasis.md) — the canonical Frobenius basis at a regular singular point: elements t^(λ+n) log^k(t)/k! + …, coordinate t = σ(z − s) or σ/z, principal branch where the basis meets a path.
- [`hypergeom.transition_matrix`](hypergeom.transition_matrix.md) — the certified transition matrix of the jets (f, …, f^(r−1)) along a path of ordinary points.
- [`hypergeom.connection_matrix`](hypergeom.connection_matrix.md) — Φ_dst⁻¹ T(path) Φ_src for local bases src/dst (or jets at the ends).
- [`hypergeom.monodromy_matrix`](hypergeom.monodromy_matrix.md) — the monodromy of a closed path, in jets at its base point or in a local basis.

## Transformations

- [`hypergeom.hyper_transform`](hypergeom.hyper_transform.md) — 2F1 rewritten by an edge of the transformation graph: 'euler', 'pfaff', '1-z', '1/z', '1/(1-z)', '1-1/z', with Gamma coefficients and principal branch factors.
- [`hypergeom.hyper_transformations`](hypergeom.hyper_transformations.md) — the edges of the 2F1 graph that apply to F (non-resonant).

## Asymptotics

- [`hypergeom.hyper_asymptotic`](hypergeom.hyper_asymptotic.md) — the expansion of F as z → limit along ph z = direction: formal series, leading term, sector, connection constants, Stokes lines and a remainder bound (certified or heuristic).

## Tutorial

```python
from wolfsymb import *
from wolfsymb.hypergeom import *
z = symbol("z")
F = hypergeometric2F1(1, 1, 2, z)                       # -log(1 - z)/z
g = hyper_germ(F, at=rational(1, 2), digits=100)        # the principal germ: 2 log 2
loop = ContinuationPath.circle(centre=1, through=rational(1, 2))
g1 = hyper_continue(g, loop, digits=100)
g1.value - g.value                                      # -4 pi i, certified to 100 digits
g1.sheet, g1 == g                                       # Sheet(z = 1/2, g[1]), False
hyper_monodromy(F, around=1, basis="local").matrix      # [[1, 2 pi i], [0, 1]]: log(1-z) -> log(1-z) + 2 pi i
hyper_asymptotic(hypergeometricU(symbol("a"), symbol("b"), z), z, direction=0).leading   # z^(-a)
```
