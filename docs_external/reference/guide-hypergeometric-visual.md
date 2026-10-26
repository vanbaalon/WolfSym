# Hypergeometric functions: fast batches, plots and visual analysis

Two layers on top of the certified engine. **The fast path** evaluates 2F1, 1F1, U, 0F1 and pFq (q+1Fq on the whole
plane: the expansion at infinity and ODE transport beyond the disk) on numpy arrays of complex doubles by a polyalgorithm in C++: the power series where |z| is small, otherwise
the cheapest convergent member of the 2F1 transformation graph (Pfaff, 1−z, 1−1/z, 1/z, 1/(1−z), ranked by the
predicted number of terms, connection formulas excluded within 0.02 of their degenerate integer differences), and
Taylor transport of the Gauss ODE where every transformed argument is near the unit circle (around e^(±iπ/3)) or
the formulas degenerate; large-|z| expansions for 1F1, U, 0F1. Every point carries an error estimate (rounding,
truncation, cancellation); points above the tolerance are recomputed by Arb at escalating precision or flagged —
never silently wrong. H-B01 (10^4 random points incl. near z = 1, e^(±iπ/3), |z| up to 10^6 and integer parameter
differences): max relative error 7.7e-14 against Arb, about 1.5·10^5 points/s on one thread and 10^6 points/s
threaded, with 3% of the points recomputed by Arb.

**The visual layer** draws a germ: the principal branch over the plane (fast path; blank where nothing reached the
tolerance), the singular points of the ODE with their local exponents, the principal cuts, a ContinuationPath
followed by certified transport with its winding word and segments colored by the ball radius, the value along
the path (Re, Im, |F| and the continuous argument), the values after k loops, the monodromy matrix (entries
recognized as rationals, multiples of πi or e^(2πiλ)), a Riemann-sheet view (the complex laboratory for elementary
closed forms, else 3D sheets F_k = e₀ Φ(b→z) T^k Y(b)), and Appell F1 on a real slice with its singular locus.

## Fast evaluation

- [`hypergeom.fast.hyper_fast`](hypergeom.fast.hyper_fast.md) — values of a hypergeometric function at many complex double points, each with an error estimate and a status (fast, arb, inexact, nonfinite, unsupported) and the route taken.
- [`hypergeom.fast.hyp2f1_fast`](hypergeom.fast.hyp2f1_fast.md) — 2F1(a, b; c; z) on arrays.
- [`hypergeom.fast.hyp1f1_fast`](hypergeom.fast.hyp1f1_fast.md) — Kummer's 1F1(a; b; z) on arrays.
- [`hypergeom.fast.hypu_fast`](hypergeom.fast.hypu_fast.md) — Tricomi's U(a, b, z) on arrays.
- [`hypergeom.fast.hyp0f1_fast`](hypergeom.fast.hyp0f1_fast.md) — 0F1(; b; z) on arrays.
- [`hypergeom.fast.hyppfq_fast`](hypergeom.fast.hyppfq_fast.md) — pFq on arrays.
- [`hypergeom.fast.fast_reference`](hypergeom.fast.fast_reference.md) — Arb values of every point (relative radius ≤ 10^-digits), rounded to double: the oracle of H-B01.
- [`hypergeom.fast.FastResult`](hypergeom.fast.FastResult.md) — the result of the fast path: values, error estimates, statuses and routes per point (numpy arrays of the broadcast shape of z).

## Heads, batches and plans

- [`hypergeom.fast.fast_head`](hypergeom.fast.fast_head.md) — (kind, p, q, parameters, z, regularized) of a hypergeometric head with numeric parameters, or None.
- [`hypergeom.fast.hyper_fast_eval`](hypergeom.fast.hyper_fast_eval.md) — the fast path for a head with numeric parameters at the points z_values (the head's argument a symbol).
- [`hypergeom.fast.hyper_fast_function`](hypergeom.fast.hyper_fast_function.md) — a vectorised callable z -> FastResult (the sampling hook of the plots).
- [`hypergeom.fast.fast_evaluate_batch`](hypergeom.fast.fast_evaluate_batch.md) — an api.BatchResult computed by the fast path when every output is a hypergeometric head with numeric or input parameters (None otherwise): the adapter for evaluate_batch.
- [`hypergeom.fast.FastPlanCache`](hypergeom.fast.FastPlanCache.md) — plans (parsed heads) for nearby evaluations; `evaluate(exprs)` groups the heads by kind and evaluates each group in one vectorised call.

## Plots of the principal branch

- [`viz.hyper_complex_plot`](viz.hyper_complex_plot.md) — the principal branch of a hypergeometric head over a rectangle (domain coloring by default), sampled by the fast path, with the singular points and the principal cuts.
- [`viz.hyper_plot`](viz.hyper_plot.md) — F along a real interval by the fast path (one line per component).

## Paths, sheets and monodromy

- [`viz.hyper_path`](viz.hyper_path.md) — F continued along a ContinuationPath: certified knots, a dense FP64 curve, the winding word and the sheet of the end germ (a HyperPath).
- [`viz.hyper_plane`](viz.hyper_plane.md) — the complex plane of a germ: principal branch, singular points, cuts and the path with its winding word, segments colored by the certified radius.
- [`viz.hyper_path_values`](viz.hyper_path_values.md) — two figures: Re F, Im F, |F| along the path with the certified knots, and the continuous arg F.
- [`viz.hyper_certainty`](viz.hyper_certainty.md) — log10 of the relative ball radius at the knots of the path.
- [`viz.hyper_sheets`](viz.hyper_sheets.md) — the values at a base point after k = -loops..loops loops around a singular point, in the value plane.
- [`viz.hyper_monodromy_figure`](viz.hyper_monodromy_figure.md) — the certified monodromy matrix around a singular point, entries recognized where they are exact, radii in the metadata.
- [`viz.hyper_riemann`](viz.hyper_riemann.md) — a Riemann-sheet view: the complex laboratory (viz.complex_lab with riemann=True) for an elementary closed form, else 3D sheets from the certified monodromy and FP64 transport.
- [`viz.hyper_explorer`](viz.hyper_explorer.md) — one linked document: plane with path, values, argument, certainty, sheets after loops and the monodromy matrix (and optionally Riemann sheets).

## Multivariate

- [`viz.appell_f1_slice`](viz.appell_f1_slice.md) — Appell F1 on a real (x, y) slice with the singular locus and the convergence square, and the complex x-plane at fixed y0.

## Tutorial

```python
import numpy as np
from wolfsymb import *
from wolfsymb import viz
from wolfsymb.hypergeom.fast import hyp2f1_fast
z = symbol("z")
r = hyp2f1_fast(1/3, 1/2, 5/4, np.linspace(-3, 3, 7) + 0.5j)
r.values, r.counts(), r.method_names()          # values, statuses, routes
F = hypergeometric2F1(1, 1, 2, z)                 # -log(1 - z)/z
viz.hyper_explorer(F).save("germ.html")         # plane + path + values + sheets + monodromy
```
