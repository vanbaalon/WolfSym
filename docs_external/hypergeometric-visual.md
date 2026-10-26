# Hypergeometric functions: fast batches, plots and visual analysis (HG6)

Two layers on top of the certified hypergeometric engine (`wolfsymb.hypergeom`; user guide:
[hypergeometric.md](hypergeometric.md)):

- **`wolfsymb.hypergeom.fast`**: double-precision evaluation of 2F1, 1F1, U, 0F1 and pFq (q+1Fq on the whole plane)
  on numpy arrays, each value with an error estimate and a status, with Arb as the fallback.
- **`wolfsymb.viz` hypergeometric views**: complex plots sampled by the fast path, branch cuts, continuation paths
  with their winding words and certainty, values along the path, sheets after loops, monodromy matrices,
  Riemann sheets, and Appell F1 slices.

Reference pages: [Hypergeometric functions: fast batches, plots and visual analysis](reference/guide-hypergeometric-visual.md)
(one page per function and option, e.g. [`hyper_fast`](reference/hypergeom.fast.hyper_fast.md),
[`viz.hyper_explorer`](reference/viz.hyper_explorer.md)).

## The fast path

```python
import numpy as np
from wolfsymb.hypergeom.fast import hyp2f1_fast, hyper_fast, FAST_STATUS
z_array = np.linspace(-3, 3, 7) + 0.5j          # any array of complex doubles
a_array = 1/3 + np.linspace(0, 1e-3, 7)          # one parameter value per point

r = hyp2f1_fast(1/3, 1/2, 5/4, np.array([0.5, 2.0, 0.5 + 0.866j, 1e4 + 3j]))
r.values                  # complex128
r.error                   # absolute error estimate per point (an Arb radius for Arb points)
r.counts()                # {'fast': 4, 'arb': 0, 'inexact': 0, 'nonfinite': 0, 'unsupported': 0}
r.method_names()          # ['direct', 'inv_z', 'ode', 'inv_z']
r.masked()                # NaN where the status is not ok
hyper_fast("u", (1/3, 1/2), z_array)            # also "1f1", "0f1", "pfq" (with p=, q=)
hyper_fast("2f1", (a_array, 1/2, 5/4), z_array) # parameters per point broadcast against z
```

**Statuses.** `fast` (estimated relative error ≤ `tol`, default 1e-12), `arb` (recomputed by Arb, or for q+1Fq
beyond the disk by the certified planner (method `planner`): a certified ball, midpoint rounded to double),
`inexact` (no route reached `tol`; with `fallback="flag"`, when Arb also stops short, or for q+1Fq points beyond the
disk when more than `certified_limit` = 64 of them miss `tol`), `nonfinite` (a pole: lower nonpositive-integer
parameters exactly as `evaluate_batch`, Gauss's divergent sum at z = 1), `unsupported` (divergent p > q + 1, q+1Fq
at z = 1 when the series diverges there). A value is never
silently wrong: a point is either within the estimate, an Arb ball, or flagged.

**Branches** are those of the heads: 2F1 / q+1Fq cut (1, ∞) continuous from below, U cut (−∞, 0] continuous from
above. Doubles are their exact binary values.

**Algorithms** (cpp/hypergeom/fast.cpp):

| function | routes |
|---|---|
| 2F1 | power series; Pfaff z/(z−1) (both forms, the one with smaller numerator parameters); connection formulas 1−z, 1−1/z, 1/z, 1/(1−z) — ranked by the predicted number of terms, skipped within 0.02 of their degenerate integer difference; Taylor transport of the Gauss ODE from 0.45 z/|z| where every transformed argument is near the unit circle (around e^(±iπ/3)) or a formula degenerates (passing z = 1 on the side of Im z: the principal branch) |
| 1F1 | series, Kummer's transformation for Re z < 0, DLMF 13.7.2 for large \|z\| |
| U | DLMF 13.7.3 (exact when terminating), DLMF 13.2.42 for small \|z\|; Arb in between |
| 0F1 | series; the Hankel expansion of I_(b−1)(2√z) (DLMF 10.40.5) for large \|z\| |
| pFq | the series for p ≤ q and for p = q + 1 with \|z\| ≤ 0.75; q+1Fq beyond: the convergent expansion at infinity (DLMF 16.8.8, \|z\| ≥ 1.8, upper parameters not differing by integers) or Taylor transport of the order-(q+1) equation from 0.45 z/\|z\| (local errors carried by the backward product of the transfer matrices); flagged points: the certified planner (at most 64 per call) |

The Gamma coefficients of the connection formulas are computed once by Arb when the parameters are shared by the
batch (the plotting case), else by a Lanczos approximation with a conditioning term in the estimate. The error
estimate covers rounding (growing with the term index), truncation (geometric tails), cancellation between the two
connection terms, the rounding of transformed arguments and of the Taylor step centres (times the slope of the
solution: the term that matters near z = 1), and for the divergent large-|z| expansions 16–100 times the first
omitted term (×100 for 1F1, whose negative axis is a Stokes line where the smallest term is not a reliable
estimate). Threads: `threads=None` splits batches above ~2000 points over the cores.

**Gate H-B01** (`tests/benchmarks/hypergeom_bench.py`, 10^4 points, fixed seed: |z| < 3, near z = 1,
near e^(±iπ/3), the unit circle, |z| in [10, 10^6], on/next to the cut; a, b, c real or complex with moderate
size, 30 % of the sets with exact integer differences a − b, c − a − b ∈ ℤ; oracle Arb at 20 digits with the exact
flags; M-series Mac):

| measure | value |
|---|---|
| max relative error of ok points (fast + Arb fallback) | 7.7e-14 |
| median relative error | 7e-16 |
| worst actual/estimated error | 1.43 where the error is ~1e-15, 0.42 where it exceeds 1e-14 |
| points recomputed by Arb | 3.4 % |
| throughput incl. fallbacks, 1 thread | 1.56·10^5 points/s |
| throughput incl. fallbacks, threads (18 cores) | 1.0·10^6 points/s |
| flag-only (no Arb), 1 thread | 2.1·10^5 points/s |
| fixed parameters on a 316×316 grid (plotting), 1 thread / threads | 7·10^5 / 6–7·10^6 points/s |
| Arb per point at 53 bits, 1 thread | 6.4·10^3 points/s |
| mpmath `fp.hyp2f1` (400 points) | 4.0·10^4 points/s; 13 % of the points off by > 1e-12 (max 3.4e-3), unflagged |
| mpmath `hyp2f1` at 15 digits | 1.4·10^3 points/s |
| SciPy | not installed in this environment |

**H-B17** (10^4 nearby 2F1 evaluations, parameters and z perturbed around a centre): 1.9·10^5/s vectorised with
per-point parameters (all fast); `FastPlanCache.evaluate` over exact expressions 5.4·10^4/s (expression parsing
dominates); the certified planner with its plan cache (`hyper_eval_batch`, 15 digits) 2.6·10^3/s.

**`evaluate_batch` adapter.** `fast_evaluate_batch(outputs, inputs, points, digits=12)` returns an
`api.BatchResult` when every output is a hypergeometric head whose parameters are numbers or inputs: fast
points are `finite` with `certified=False` and the error estimate as radius, Arb points `finite` and certified,
the rest `precisionExhausted` / `nonfinite` / `unsupported` (None when an output does not fit: then the certified
evaluator applies).

## Visual analysis

```python
from wolfsymb import symbol, hypergeometric2F1, hypergeometricU, rational, viz
from wolfsymb.hypergeom import ContinuationPath
z = symbol("z")
F = hypergeometric2F1(1, 1, 2, z)                       # -log(1 - z)/z

viz.hyper_complex_plot(F, x=(-2, 3), y=(-2, 2))         # principal branch + singular points + cut
hp = viz.hyper_path(F)                                  # default: one loop around z = 1 from 1/2
hp.word, hp.sheet, hp.end_value                         # ((1, 1),), Sheet(z = 1/2, g[1]), 2 log 2 - 4 pi i
viz.hyper_plane(F, hp=hp)                               # the plane with the path, its word and certainty
values, argument = viz.hyper_path_values(hp)            # Re/Im/|F| and the continuous arg F along the path
viz.hyper_certainty(hp)                                 # log10 relative ball radius at the knots
viz.hyper_sheets(F, 1, loops=2)                         # F(1/2) after k loops: steps of -4 pi i
viz.hyper_monodromy_figure(F, 1)                        # [[1, 2 pi i], [0, 1]] in the local basis
viz.hyper_riemann(F)                                    # complex_lab Riemann view of -log(1 - z)/z
viz.hyper_riemann(hypergeometric2F1(rational(1, 3), rational(1, 2), rational(5, 4), z))   # transported sheets
viz.hyper_explorer(F).save("germ.html")                 # everything in one linked document
viz.appell_f1_slice(1/3, 1/2, 1/4, 3/2)                 # Appell F1: real slice + complex x-plane
```

- **Complex plot.** Domain coloring (or `component="abs"`, `"logabs"`, `"re"`, `"im"`, `"arg"`) of the principal
  branch, sampled by the fast path with Arb fallback; points that reach neither are blank. The scene marks the
  singular points of the ODE (metadata: branch point of the principal branch or not, local exponents) and the
  principal cuts (dashed, with the convention). The browser cannot evaluate hypergeometric heads, so these figures
  carry sampled data; `viz.complex_plot`, `viz.complex_density` (`norm="log"` → `"logabs"`) and `viz.plot` of a single
  head with numeric parameters and a symbolic argument delegate here (`data_context["delegated_from"]`; options
  without a meaning for sampled data raise ValueError). q+1Fq plots fill the plane (3F2, 4F3, 5F4 on [−3, 3]²: every
  point fast).
- **Paths.** `hyper_path` carries the principal germ at the first vertex along the path with the engine's
  certified transition matrices (one per segment, applied to the jet in exact ball arithmetic); between the
  knots an FP64 RK4 curve starts from each knot (`dense_mismatch` reports its agreement with the next knot). The
  plane draws the path with direction arrows, its reduced winding word (γ₁ = one positive loop around z = 1) and
  segments colored by the certified relative radius at their knots: green ≥ `digits` digits, amber ≥ 60 %, red
  fewer.
- **Sheets and monodromy.** `hyper_sheets` shows the certified values at the base point after k loops;
  `hyper_monodromy_figure` the certified matrix with entries recognized as rationals, multiples of πi or
  e^(2πiλ) (radii in the metadata).
- **Riemann sheets.** With an elementary closed form (via `hyper_simplify`) the view is the existing complex
  laboratory (`viz.complex_lab(..., riemann=True)`: connected log/power sheets, draggable path). Otherwise the
  sheets are F_k(z) = e₀ Φ(b→z) T^k Y_F(b) with the certified jet monodromy T at the base point b and an FP64
  fundamental matrix Φ along b → z, drawn as 3D meshes (height Re, Im or |F|, color = sheet) over the plane slit
  along the rays from the singular points away from b (for 2F1 from b = 1/2 these are the principal cuts), with the
  lifted path.
- **Appell F1.** Values by single sums of fast 2F1 values, Σ (a)_m (b1)_m/((c)_m m!) x^m 2F1(a+m, b2; c+m; y)
  (|x| ≤ |y|, |x| < 0.95) or the symmetric sum in y, principal in the other variable; the real slice shows the
  singular locus x y (x−1)(y−1)(x−y) = 0 and the convergence square, the complex x-plane at y0 the points 0, 1, y0
  and the cut (1, ∞). Spot values agree with the certified `hypergeom.multi_eval` to 1e-15.

Every figure records how its numbers were obtained in `data_context` (fast estimates vs Arb balls vs certified
transport). Tests (`tests/unit/test_viz_hypergeometric.py`) check the specs — layers, scene metadata, data —
without rendering.

## Scripts

The views have script names (`.ws`): `hyperFast` (hyper_fast_eval), `hyperPlot` (hyper_complex_plot),
`hyperPlane`, `hyperPathPlot` (hyper_path_values), `hyperSheets`, `hyperMonodromyPlot` (hyper_monodromy_figure),
`hyperRiemann`, `hyperExplorer` and `appellF1Slice`; `wolfsymb run --figures` writes the figures.

```ws
hyperFast(hypergeometric2F1(1/3, 1/2, 5/4, z), {1/2, 2 + I, -3})
p = hyperPlot(hypergeometric2F1(1/3, 1/2, 5/4, z), {-2, 2}, {-1, 1})
s = hyperSheets(hypergeometric2F1(1/3, 1/2, 5/4, z), 1)
```

## Limits

- The fast path covers moderate parameters; large parameters fall back to Arb more often (e.g. the shifted
  parameters a + m of Appell sums near the cut). 1F1/0F1 with heavy cancellation go to Arb, and so does U for
  Re z < 0 with large 2a − b (U is recessive there and neither transport direction is stable); elsewhere U in
  4 < |z| < 25 is now transported from an asymptotic anchor (H-B01-U: Arb recomputes 5 % of the points).
- The ODE route is not the conformal-mapping method of Jacobs–Piret–Fornberg; it serves the same region (around
  e^(±iπ/3)) at ~2–4 times the cost of a transformation.
- The fast estimates are estimates; only Arb points (and the certified knots of paths) are enclosures.
