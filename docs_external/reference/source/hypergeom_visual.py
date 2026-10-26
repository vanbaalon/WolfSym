"""Reference sources: HG6 -- the fast double-precision path of the hypergeometric heads (wolfsymb.hypergeom.fast,
cpp/hypergeom/fast.cpp) and the visual analysis of hypergeometric germs (wolfsymb.viz.hypergeometric): complex
plots sampled by the fast path, branch cuts, continuation paths with winding words and certainty coloring,
sheets after loops, monodromy matrices, Riemann sheets, Appell F1 slices.

The viz names are exported from wolfsymb.viz and excluded from the generated pages of visualization.py
(SPECIAL_VIZ)."""

from build_reference import entry

G = ["hypergeometric-visual"]
SETUP = ("from wolfsymb import viz\n"
         "from wolfsymb.hypergeom import ContinuationPath\n"
         "from wolfsymb.hypergeom.fast import *\n"
         "import numpy as np\n"
         "z, a = symbols('z a')\n"
         "F = hypergeometric2F1(1, 1, 2, z)            # = -log(1 - z)/z\n"
         "G = hypergeometric2F1(rational(1, 3), rational(1, 2), rational(5, 4), z)\n")
MF = "wolfsymb.hypergeom.fast"
MV = "wolfsymb.viz"

GUIDE = dict(
    name="hypergeometric-visual",
    title="Hypergeometric functions: fast batches, plots and visual analysis",
    summary="""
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
""",
    sections=[
        ("Fast evaluation", ["hypergeom.fast.hyper_fast", "hypergeom.fast.hyp2f1_fast", "hypergeom.fast.hyp1f1_fast",
                             "hypergeom.fast.hypu_fast", "hypergeom.fast.hyp0f1_fast", "hypergeom.fast.hyppfq_fast",
                             "hypergeom.fast.fast_reference"]),
        ("Heads, batches and plans", ["hypergeom.fast.fast_head", "hypergeom.fast.hyper_fast_eval",
                                      "hypergeom.fast.hyper_fast_function", "hypergeom.fast.fast_evaluate_batch",
                                      "hypergeom.fast.FastPlanCache"]),
        ("Plots of the principal branch", ["viz.hyper_complex_plot", "viz.hyper_plot"]),
        ("Paths, sheets and monodromy", ["viz.hyper_path", "viz.hyper_plane", "viz.hyper_path_values",
                                         "viz.hyper_certainty", "viz.hyper_sheets", "viz.hyper_monodromy_figure",
                                         "viz.hyper_riemann", "viz.hyper_explorer"]),
        ("Multivariate", ["viz.appell_f1_slice"]),
    ],
    tutorial="""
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
""",
)

FAST_ALG = """
- 2F1: the power series (|z| ≤ 0.75 or cheapest), Pfaff z/(z−1) in both forms (the one with the smaller numerator
  parameters), the connection formulas 1−z (DLMF 15.8.4), 1−1/z (A&S 15.3.9), 1/z (DLMF 15.8.2), 1/(1−z)
  (DLMF 15.8.3) with Gamma coefficients (computed once by Arb when the parameters are shared by the batch, else a
  Lanczos approximation with a conditioning estimate), ranked by the predicted number of terms (López and Temme's
  region choice, J. L. López, N. M. Temme, *New series expansions of the Gauss hypergeometric function*, Adv.
  Comput. Math. 39 (2013)); connection formulas within 0.02 of a degenerate integer difference are skipped.
- Near e^(±iπ/3) and in degenerate cases: Taylor transport of the Gauss ODE from 0.45 z/|z| with steps of half the
  distance to the singular points, passing z = 1 on the side of Im z (the principal branch); this plays the role of
  the conformal-mapping method of Jacobs, Piret and Fornberg for the region no transformation covers
  (D. Jacobs, P. Piret, B. Fornberg, *Fast and accurate computation of the Gauss hypergeometric function*, 2022 —
  not implemented as such).
- q+1Fq beyond |z| = 0.75 (Arb has no method there): the convergent expansion at infinity (DLMF 16.8.8, |z| ≥ 1.8,
  upper parameters not differing by integers, Gamma coefficients by Arb once per batch), else Taylor transport of the
  order-(q+1) generalized hypergeometric equation from 0.45 z/|z| (steps of half the distance to 0 and 1, z = 1
  passed on the side of Im z), the local errors carried to z by the backward product of the transfer matrices; points
  still above ``tol`` go to the certified planner (hyper_eval) when at most ``certified_limit`` of them, else are
  flagged. H-B01-PFQ (120 points vs the planner at 20 digits): max error 5.9e-15, 96 % fast.
- 1F1: series, Kummer's transformation for Re z < 0, DLMF 13.7.2 for large |z|; U: DLMF 13.7.3 (exact when it
  terminates), DLMF 13.2.42 for small |z|; 0F1: series, the Hankel expansion DLMF 10.40.5 of I_(b−1)(2√z).
- Error estimate per point: eps Σ (2 + w_k)|t_k| plus a geometric tail for series; coefficient, power and
  cancellation errors for connection formulas; the error vector of the jet propagated through |T| for the ODE;
  first omitted term × 16–100 for the divergent expansions (×100 on the Stokes line of 1F1). Points above
  ``tol`` go to Arb (acb_hypgeom_2f1 with the exact integer-difference flags, acb_hypgeom_m/u/0f1/pfq) at 64,
  128, … bits.
- Validation (tests/unit/test_hypergeom_fast.py, tests/benchmarks/hypergeom_bench.py): on the H-B01 corpus the
  actual error never exceeds 1.5 × the estimate where it is above 1e-14, and every returned ok value agrees with
  Arb to 1e-12.
"""

VIS_ALG = """
- Knots of a path: the principal germ at the first vertex (hyper_germ), then the certified transition matrix of
  each segment (cpp/holonomic Taylor transport with majorant tail bounds) applied to the jet in exact ball
  arithmetic; the dense curve between knots is an FP64 RK4 integration of the ODE started at each knot.
- Sheets: F_k(z) = e₀ Φ(b → z) T^k Y_F(b) with the certified jet monodromy T at the base point b and the FP64
  fundamental matrix Φ along the segment b → z, over the plane slit along the rays from the singular points away
  from b (for 2F1 at b = 1/2: the principal cuts).
- Winding words: the reduced word of ray crossings (hypergeom.ContinuationPath.word).
"""


def opt(*lines):
    return "\n".join(lines)


ENTRIES = [
    entry("hypergeom.fast.hyper_fast",
          [("hyper_fast(kind, params, z, tol=1e-12, fallback='arb')",
            "values of a hypergeometric function at many complex double points, each with an error estimate and a "
            "status (fast, arb, inexact, nonfinite, unsupported) and the route taken.")],
          module=MF, impl=f"{MF}.hyper_fast",
          summary="Fast FP64 evaluation of 2F1, 1F1, U, 0F1 and pFq on arrays, with Arb fallback (HG6, H-B01).",
          details=["`kind`: \"2f1\" (a, b, c), \"1f1\" (a, b), \"u\" (a, b), \"0f1\" (b), \"pfq\" (upper then lower, "
                   "with `p`, `q`). Parameters may be arrays broadcast against z (nearby parameters per point).",
                   "Returns a `FastResult`: `values`, `error` (absolute estimate; for Arb points the radius plus the "
                   "rounding of the midpoint), `status`, `method`, `ok`, `certified`, `counts()`, `method_counts()`, "
                   "`masked()` (NaN where not ok), `seconds`, `throughput`.",
                   "Branches as the heads: 2F1/q+1Fq cut (1, ∞) continuous from below, U cut (−∞, 0] continuous from "
                   "above; doubles are their exact binary values. Lower-parameter poles are `nonfinite` (as "
                   "`evaluate_batch`), divergent p > q + 1 `unsupported`.",
                   "q+1Fq beyond the unit disk (Arb has no method): the expansion at infinity or ODE transport in "
                   "double precision; points still above `tol` are recomputed by the certified planner when there "
                   "are at most `certified_limit` (default 64) of them (status arb, method planner), else flagged "
                   "inexact."],
          setup=SETUP,
          examples={"Basic examples": [
              "r = hyper_fast('2f1', (1/3, 1/2, 5/4), np.array([0.5, 2.0, 0.5 + 0.866j, 1e4 + 3j]))\n"
              "r.values",
              "r.counts(), list(r.method_names())",
              "# -log(1 - z)/z, continuous from below on the cut\n"
              "x = np.array([1.5, 2.0, 7.0])\n"
              "np.max(np.abs(hyper_fast('2f1', (1, 1, 2), x).values + np.log(1 - (x - 1e-300j)) / x))"],
              "Scope": ["hyper_fast('u', (1/3, 1/2), np.array([-2.0, 30.0, 0.5 + 4j])).values",
                        "hyper_fast('pfq', (1/2, 1/4, 1/3, 3/2, 7/4), np.array([0.5, 2.0]), p=3, q=2).counts()",
                        "# parameters per point (nearby parameters)\n"
                        "hyper_fast('2f1', (1/3 + np.linspace(0, 1e-3, 4), 1/2, 5/4), 0.7j).values"],
              "Options": [opt("r = hyper_fast('2f1', (1, 2, 3), np.array([0.25, 0.9j]), regularized=True, tol=1e-10,",
                              "               fallback='flag', threads=1, max_prec=512)", "r.values, r.counts()"),
                          "hyper_fast('pfq', (1/2, 3/2, 9/4), 0.3, p=1, q=2).values",
                          "# q+1Fq beyond the disk: flagged points recomputed by the certified planner (at most 4 here)\n"
                          "r = hyper_fast('pfq', (1, 1, 1, 2, 2), np.array([1.0, 2.0, 191.5 + 13j]), p=3, q=2,\n"
                          "               certified_limit=4)\n"
                          "list(r.method_names()), r.values[0]          # 3F2(1, 1, 1; 2, 2; 1) = zeta(2)",
                          "# method= forces a 2F1 route (testing): the ODE transport at a point near e^(i pi/3)\n"
                          "hyper_fast('2f1', (1/3, 1/2, 5/4), 0.5 + 0.86j, method='ode').values"],
              "Possible issues": ["# a pole of the ordinary function, Gauss's divergent sum at z = 1\n"
                                  "[FAST_STATUS[s] for s in hyper_fast('2f1', (1, 1, 1.5), np.array([1.0])).status]",
                                  "# without the Arb fallback, doubtful points stay flagged (masked() gives NaN)\n"
                                  "hyper_fast('2f1', (0.25, 0.5, 2.0), np.array([1.0, 0.5]), fallback='flag').masked()"]},
          trust="fast points: estimated error ≤ tol (not a proof); Arb points: certified balls",
          algorithms=FAST_ALG, related=["hypergeom.fast.fast_evaluate_batch", "viz.hyper_complex_plot"], guides=G),
    entry("hypergeom.fast.hyp2f1_fast", [("hyp2f1_fast(a, b, c, z, **options)", "2F1(a, b; c; z) on arrays.")],
          module=MF, impl=f"{MF}.hyp2f1_fast", summary="Fast 2F1 on arrays (see hyper_fast).", setup=SETUP,
          examples={"Basic examples": ["hyp2f1_fast(1/3, 1/2, 5/4, np.linspace(-0.9, 0.9, 4)).values"]},
          related=["hypergeom.fast.hyper_fast"], guides=G),
    entry("hypergeom.fast.hyp1f1_fast", [("hyp1f1_fast(a, b, z, **options)", "Kummer's 1F1(a; b; z) on arrays.")],
          module=MF, impl=f"{MF}.hyp1f1_fast", summary="Fast 1F1 on arrays (see hyper_fast).", setup=SETUP,
          examples={"Basic examples": ["# 1F1(1; 2; z) = (e^z - 1)/z\n"
                                       "w = np.array([0.5, -30.0, 40 + 3j])\n"
                                       "np.max(np.abs(hyp1f1_fast(1, 2, w).values / ((np.exp(w) - 1) / w) - 1))"]},
          related=["hypergeom.fast.hyper_fast"], guides=G),
    entry("hypergeom.fast.hypu_fast", [("hypu_fast(a, b, z, **options)", "Tricomi's U(a, b, z) on arrays.")],
          module=MF, impl=f"{MF}.hypu_fast", summary="Fast U on arrays, principal branch (see hyper_fast).",
          setup=SETUP, examples={"Basic examples": ["hypu_fast(1/2, 1/2, np.array([0.7, 30.0])).values"]},
          related=["hypergeom.fast.hyper_fast"], guides=G),
    entry("hypergeom.fast.hyp0f1_fast", [("hyp0f1_fast(b, z, **options)", "0F1(; b; z) on arrays.")],
          module=MF, impl=f"{MF}.hyp0f1_fast", summary="Fast 0F1 on arrays (see hyper_fast).", setup=SETUP,
          examples={"Basic examples": ["# 0F1(; 1/2; z) = cosh(2 sqrt z)\n"
                                       "w = np.array([2.0, -200.0, 150 + 40j])\n"
                                       "np.max(np.abs(hyp0f1_fast(0.5, w).values / np.cosh(2 * np.sqrt(w)) - 1))"]},
          related=["hypergeom.fast.hyper_fast"], guides=G),
    entry("hypergeom.fast.hyppfq_fast", [("hyppfq_fast(a_list, b_list, z, **options)", "pFq on arrays.")],
          module=MF, impl=f"{MF}.hyppfq_fast",
          summary="Fast pFq on arrays: the dedicated kinds for (0,1), (1,1), (2,1); the series elsewhere.",
          setup=SETUP, examples={"Basic examples": ["hyppfq_fast([1/2, 1/4, 1/3], [3/2, 7/4], np.array([0.5, -0.9])).values",
                                                    "hyppfq_fast([-3, 1/4, 1/3], [3/2], 7.0).method_names()"]},
          related=["hypergeom.fast.hyper_fast"], guides=G),
    entry("hypergeom.fast.fast_reference",
          [("fast_reference(kind, params, z, digits=30)", "Arb values of every point (relative radius ≤ 10^-digits), "
                                                          "rounded to double: the oracle of H-B01.")],
          module=MF, impl=f"{MF}.fast_reference", summary="Arb reference values on arrays.", setup=SETUP,
          examples={"Basic examples": ["ref = fast_reference('2f1', (1/3, 1/2, 5/4), np.array([0.5 + 0.866j]), digits=25)\n"
                                       "ref.values, ref.counts()"]},
          trust="certified (Arb balls; midpoints rounded to double)", related=["hypergeom.fast.hyper_fast"], guides=G),
    entry("hypergeom.fast.fast_head",
          [("fast_head(expr)", "(kind, p, q, parameters, z, regularized) of a hypergeometric head with numeric "
                               "parameters, or None.")],
          module=MF, impl=f"{MF}.fast_head", summary="Parse a head for the fast path.", setup=SETUP,
          examples={"Basic examples": ["fast_head(G)", "fast_head(hypergeometric2F1(a, 1, 2, z)) is None"]},
          related=["hypergeom.fast.hyper_fast_eval"], guides=G),
    entry("hypergeom.fast.hyper_fast_eval",
          [("hyper_fast_eval(expr, z_values)", "the fast path for a head with numeric parameters at the points "
                                               "z_values (the head's argument a symbol).")],
          module=MF, impl=f"{MF}.hyper_fast_eval", summary="Fast values of a head expression.", setup=SETUP,
          examples={"Basic examples": ["hyper_fast_eval(G, np.array([0.1, 0.2])).values",
                                       "hyper_fast_eval(hypergeometricU(rational(1, 3), rational(1, 2), 3), tol=1e-10).values"],
                    "Options": ["hyper_fast_eval(G, z_values=[0.5j]).values"]},
          related=["hypergeom.fast.hyper_fast_function"], guides=G),
    entry("hypergeom.fast.hyper_fast_function",
          [("hyper_fast_function(expr)", "a vectorised callable z -> FastResult (the sampling hook of the plots).")],
          module=MF, impl=f"{MF}.hyper_fast_function", summary="A sampler for a head.", setup=SETUP,
          examples={"Basic examples": ["f = hyper_fast_function(G)\nf(np.array([0.3, 2.0])).values, f.kind"]},
          related=["viz.hyper_complex_plot"], guides=G),
    entry("hypergeom.fast.fast_evaluate_batch",
          [("fast_evaluate_batch(outputs, inputs, points, digits=12)",
            "an api.BatchResult computed by the fast path when every output is a hypergeometric head with numeric "
            "or input parameters (None otherwise): the adapter for evaluate_batch.")],
          module=MF, impl=f"{MF}.fast_evaluate_batch",
          summary="evaluate_batch of hypergeometric heads through the fast path (H-B17).",
          details=["Fast points are `finite` with `certified=False` and the error estimate as radius; Arb points "
                   "`finite` with `certified=True`; points that reach neither `precisionExhausted`; poles "
                   "`nonfinite`; no method `unsupported`. `digits` ≤ 15."],
          setup=SETUP,
          examples={"Basic examples": [
              "outs = [G, hypergeometric2F1(a, rational(1, 2), rational(5, 4), z)]\n"
              "b = fast_evaluate_batch(outs, [z, a], [[0.5, 0.25], [2.0, 0.3], [1.0, 0.5]])\n"
              "b, b.values[1], b.certified[2]",
              "# the certified batch gives the same statuses and values to 12 digits\n"
              "c = evaluate_batch(outs, [z, a], [[0.5, 0.25], [2.0, 0.3], [1.0, 0.5]], digits=15)\n"
              "np.max(np.abs(b.values - c.values) / np.abs(c.values))"],
              "Options": [opt("fast_evaluate_batch([G], [z], [[0.5], [3.0]], digits=10, tol=1e-11, threads=1,",
                              "                    fallback='flag').counts()")]},
          related=["hypergeom.fast.hyper_fast"], guides=G),
    entry("hypergeom.fast.FastPlanCache",
          [("FastPlanCache(maxsize=4096)", "plans (parsed heads) for nearby evaluations; `evaluate(exprs)` groups the "
                                           "heads by kind and evaluates each group in one vectorised call.")],
          module=MF, impl=f"{MF}.FastPlanCache", summary="Cached plans for batches of nearby heads (H-B17).",
          setup=SETUP,
          examples={"Basic examples": [
              "cache = FastPlanCache(maxsize=100)\n"
              "exprs = [hypergeometric2F1(rational(1, 3), rational(1, 2), rational(5, 4), rational(k, 10)) for k in range(1, 4)]\n"
              "cache.evaluate(exprs + exprs).values, cache.hits, cache.misses"]},
          related=["hypergeom.fast.fast_evaluate_batch"], guides=G),
    # ------------------------------------------------------------------------------------------------ viz
    entry("viz.hyper_complex_plot",
          [("viz.hyper_complex_plot(F, x=(-2.5, 2.5), y=(-2, 2))",
            "the principal branch of a hypergeometric head over a rectangle (domain coloring by default), sampled "
            "by the fast path, with the singular points and the principal cuts.")],
          module=MV, impl=f"{MV}.hyper_complex_plot",
          summary="Complex plot of a hypergeometric head by the fast path (HG6).",
          details=["Points whose fast estimate exceeds `tol` are recomputed by Arb; points that reach neither (poles, "
                   "no method) stay blank. `data_context` records the counts of statuses and routes (plus "
                   "`metadata`). q+1Fq (3F2, 4F3, …) fills the whole plane.",
                   "`viz.complex_plot` / `viz.complex_density` of a single hypergeometric head with numeric "
                   "parameters and a symbolic argument delegate to this function (the browser cannot evaluate the "
                   "heads); `viz.plot` of such a head delegates to `hyper_plot`.",
                   "The scene marks each singular point of the ODE (metadata: branch point of the principal branch "
                   "or not, local exponents) and each principal cut (dashed)."],
          setup=SETUP,
          examples={"Basic examples": ["fig = viz.hyper_complex_plot(F, x=(-2, 3), y=(-2, 2), resolution=40)\n"
                                       "fig.spec.to_dict()['data_context']['status']",
                                       "[n['metadata'] for n in fig.spec.to_dict()['scene'] if n['metadata'].get('kind') == 'singular_point']"],
                    "Options": [opt("fig = viz.hyper_complex_plot(hypergeometricU(rational(1, 3), rational(1, 2), z),",
                                    "    x=(-3, 3), y=(-2, 2), resolution=24, component='abs', tol=1e-9, threads=1,",
                                    "    cuts=True, singular=False, title='U', width=760, height=600,",
                                    "    metadata={'note': 'example'})",
                                    "fig.spec.to_dict()['plots'][0]['mode']"),
                                "# delegation: viz.complex_plot of a head is drawn here (3F2 fills the plane)\n"
                                "P = hypergeometricPFQ([rational(1, 3), rational(1, 2), rational(1, 4)], "
                                "[rational(3, 2), rational(7, 4)], z)\n"
                                "viz.complex_plot(P, x=(-3, 3), y=(-3, 3), resolution=24).spec.to_dict()['data_context']"
                                "['status']"]},
          related=["viz.hyper_plane", "hypergeom.fast.hyper_fast"], guides=G),
    entry("viz.hyper_plot",
          [("viz.hyper_plot(F, x=(-1, 0.95))", "F along a real interval by the fast path (one line per component).")],
          module=MV, impl=f"{MV}.hyper_plot", summary="Line plot of a hypergeometric head by the fast path.",
          setup=SETUP,
          examples={"Basic examples": ["viz.hyper_plot(G, x=(-3, 3))"],
                    "Options": [opt("viz.hyper_plot(G, x=(-1, 3), samples=60, components=('re', 'im', 'abs'), tol=1e-10,",
                                    "               threads=1, title='2F1', width=700, height=400, metadata={})"),
                                "# viz.plot of a head delegates here (Re and Im: the cut z > 1 lies in the interval)\n"
                                "viz.plot(F, z=(-2, 3)).spec.to_dict()['data_context']['delegated_from']"]},
          related=["viz.hyper_complex_plot"], guides=G),
    entry("viz.hyper_path",
          [("viz.hyper_path(F, path)", "F continued along a ContinuationPath: certified knots, a dense FP64 curve, "
                                       "the winding word and the sheet of the end germ (a HyperPath).")],
          module=MV, impl=f"{MV}.hyper_path", summary="Continuation path data for the visual analysis.",
          details=["Default path: a loop around the branch point (z = 1 for q+1Fq from 1/2, z = 0 for U from 1).",
                   "Fields: points, knot_s, knot_values, knot_radius, knot_relative, s, z, values, word, word_latex, "
                   "sheet, germ, start, dense_mismatch; `end_value`, `to_dict()`."],
          setup=SETUP,
          examples={"Basic examples": ["hp = viz.hyper_path(F)\nhp.word, hp.sheet, hp.end_value",
                                       "# one positive loop around z = 1 adds -2 pi i / z0 = -4 pi i\n"
                                       "abs(hp.end_value - (2*np.log(2) - 4j*np.pi))"],
                    "Options": ["hp = viz.hyper_path(G, ContinuationPath.to(2, start=rational(1, 2), passing='above_1'),"
                                " digits=25, samples=6)\nhp.end_value, hp.knot_relative.max()"]},
          trust="knots: numerically_enclosed; dense curve: FP64",
          algorithms=VIS_ALG, related=["viz.hyper_plane", "hypergeom.hyper_continue"], guides=G),
    entry("viz.hyper_plane",
          [("viz.hyper_plane(F, path)", "the complex plane of a germ: principal branch, singular points, cuts and the "
                                        "path with its winding word, segments colored by the certified radius.")],
          module=MV, impl=f"{MV}.hyper_plane", summary="Complex plane with a continuation path (HG6).",
          setup=SETUP,
          examples={"Basic examples": ["fig = viz.hyper_plane(F, resolution=32)\n"
                                       "[n['metadata'] for n in fig.spec.to_dict()['scene'] if n['metadata'].get('kind') == 'winding_word']"],
                    "Options": [opt("hp = viz.hyper_path(F, digits=20, samples=4)",
                                    "fig = viz.hyper_plane(F, x=(-1, 2.5), y=(-1.2, 1.2), resolution=24, component='phase',",
                                    "                      digits=20, samples=4, tol=1e-9, threads=1, title='loop', hp=hp)",
                                    "fig")]},
          algorithms=VIS_ALG, related=["viz.hyper_path", "viz.hyper_explorer"], guides=G),
    entry("viz.hyper_path_values",
          [("viz.hyper_path_values(hp)", "two figures: Re F, Im F, |F| along the path with the certified knots, and "
                                         "the continuous arg F.")],
          module=MV, impl=f"{MV}.hyper_path_values", summary="Values along a continuation path.", setup=SETUP,
          examples={"Basic examples": ["values, argument = viz.hyper_path_values(viz.hyper_path(F, samples=4))\n"
                                       "argument.spec.to_dict()['plots'][0]['data'][-1]"],
                    "Options": ["viz.hyper_path_values(viz.hyper_path(F, samples=4), title='F', width=700, height=400)"]},
          related=["viz.hyper_path"], guides=G),
    entry("viz.hyper_certainty",
          [("viz.hyper_certainty(hp)", "log10 of the relative ball radius at the knots of the path.")],
          module=MV, impl=f"{MV}.hyper_certainty", summary="Certainty along a continuation path.", setup=SETUP,
          examples={"Basic examples": ["viz.hyper_certainty(viz.hyper_path(F, samples=4))"],
                    "Options": ["viz.hyper_certainty(viz.hyper_path(F, samples=4), title='radius', width=700, height=300)"]},
          related=["viz.hyper_path"], guides=G),
    entry("viz.hyper_monodromy_figure",
          [("viz.hyper_monodromy_figure(F, around)", "the certified monodromy matrix around a singular point, entries "
                                                     "recognized where they are exact, radii in the metadata.")],
          module=MV, impl=f"{MV}.hyper_monodromy_figure", summary="Monodromy matrix display.", setup=SETUP,
          examples={"Basic examples": ["fig = viz.hyper_monodromy_figure(F, 1)\n"
                                       "[n['text'] for n in fig.spec.to_dict()['scene'] if n['metadata'].get('kind') == 'monodromy_entry']",
                                       "# non-resonant: e^(2 pi i (c - a - b)) on the diagonal\n"
                                       "[n['text'] for n in viz.hyper_monodromy_figure(G, 1).spec.to_dict()['scene'] "
                                       "if n['metadata'].get('kind') == 'monodromy_entry']"],
                    "Options": ["viz.hyper_monodromy_figure(F, 0, basepoint=rational(1, 2), basis='jets', digits=15, "
                                "title='around 0').spec.to_dict()['data_context']['matrix'][0][0]"]},
          trust="numerically_enclosed", related=["hypergeom.hyper_monodromy"], guides=G),
    entry("viz.hyper_sheets",
          [("viz.hyper_sheets(F, around, loops=2)", "the values at a base point after k = -loops..loops loops around "
                                                    "a singular point, in the value plane.")],
          module=MV, impl=f"{MV}.hyper_sheets", summary="Sheets reached by loops.", setup=SETUP,
          examples={"Basic examples": ["fig = viz.hyper_sheets(F, 1)\n"
                                       "[n['text'] for n in fig.spec.to_dict()['scene'] if n['metadata'].get('kind') == 'constant_step']"],
                    "Options": ["viz.hyper_sheets(G, 1, basepoint=rational(1, 4), loops=1, digits=15, title='G')"
                                ".spec.to_dict()['data_context']['values']"]},
          trust="numerically_enclosed", related=["viz.hyper_monodromy_figure"], guides=G),
    entry("viz.hyper_riemann",
          [("viz.hyper_riemann(F, sheets=3)", "a Riemann-sheet view: the complex laboratory (viz.complex_lab with "
                                              "riemann=True) for an elementary closed form, else 3D sheets from the "
                                              "certified monodromy and FP64 transport.")],
          module=MV, impl=f"{MV}.hyper_riemann", summary="Riemann sheets of a hypergeometric function.",
          setup=SETUP,
          examples={"Basic examples": ["viz.hyper_riemann(F).spec.to_dict()['data_context']",
                                       "fig = viz.hyper_riemann(G, resolution=13, sheets=2)\n"
                                       "[n['name'] for n in fig.spec.to_dict()['three']['nodes']]"],
                    "Options": [opt("fig = viz.hyper_riemann(G, around=1, sheets=2, component='re', x=(-1, 2), y=(-1, 1),",
                                    "    resolution=11, path=ContinuationPath.circle(centre=1, through=rational(1, 2), vertices=8),",
                                    "    basepoint=rational(1, 2), digits=15, method='transport', clip=(-3, 3), title='G')",
                                    "fig.spec.to_dict()['data_context']['slits']")]},
          algorithms=VIS_ALG, related=["viz.complex_lab", "viz.hyper_sheets"], guides=G),
    entry("viz.hyper_explorer",
          [("viz.hyper_explorer(F, path)", "one linked document: plane with path, values, argument, certainty, sheets "
                                           "after loops and the monodromy matrix (and optionally Riemann sheets).")],
          module=MV, impl=f"{MV}.hyper_explorer", summary="All views of a hypergeometric germ (HGE §15 item 10).",
          setup=SETUP,
          examples={"Basic examples": ["doc = viz.hyper_explorer(F, resolution=24, samples=4)\n"
                                       "[p['name'] for p in doc.spec.to_dict()['panels']]"],
                    "Options": [opt("viz.hyper_explorer(G, ContinuationPath.circle(centre=1, through=rational(1, 2), vertices=8),",
                                    "    around=1, loops=1, x=(-1, 2.5), y=(-1.2, 1.2), resolution=16, digits=15, samples=3,",
                                    "    riemann=True, title='G', width=1000)")]},
          related=["viz.hyper_plane", "viz.hyper_sheets"], guides=G),
    entry("viz.appell_f1_slice",
          [("viz.appell_f1_slice(a, b1, b2, c)", "Appell F1 on a real (x, y) slice with the singular locus and the "
                                                 "convergence square, and the complex x-plane at fixed y0.")],
          module=MV, impl=f"{MV}.appell_f1_slice", summary="Appell F1 slice views (HG5 + HG6).",
          details=["Values by single sums of fast 2F1 values: Σ (a)_m (b1)_m/((c)_m m!) x^m 2F1(a+m, b2; c+m; y) where "
                   "|x| ≤ |y| and |x| < 0.95, the symmetric sum in y where |y| < 0.95; blank elsewhere."],
          setup=SETUP,
          examples={"Basic examples": ["doc = viz.appell_f1_slice(1/3, 1/2, 1/4, 3/2, resolution=15)\n"
                                       "[p['name'] for p in doc.spec.to_dict()['panels']]"],
                    "Options": [opt("viz.appell_f1_slice(1/3, 1/2, 1/4, 3/2, x=(-1.2, 1.2), y=(-1.2, 1.2), y0=0.3,",
                                    "    resolution=11, component='abs', complex_x=(-1.5, 2.5), complex_y=(-1.5, 1.5),",
                                    "    tol=1e-9, threads=1, title='F1', width=1000)")]},
          related=["hypergeom.appell_f1", "hypergeom.multi_eval"], guides=G),
]

# script names of the fast path and the visual analysis (hypergeometric engine integration)
_WS = {
    "hypergeom.fast.hyper_fast_eval": ("hyperFast", "hyperFast(hypergeometric2F1(1/3, 1/2, 5/4, 1/2))\n"
                                                    "hyperFast(hypergeometric2F1(1/3, 1/2, 5/4, z), {1/2, 2 + I, -3})"),
    "viz.hyper_complex_plot": ("hyperPlot", "p = hyperPlot(hypergeometric2F1(1/3, 1/2, 5/4, z), {-2, 2}, {-1, 1})"),
    "viz.hyper_plane": ("hyperPlane", "q = hyperPlane(hypergeometric2F1(1/3, 1/2, 5/4, z))"),
    "viz.hyper_path_values": ("hyperPathPlot",
                              "r = hyperPathPlot(hypergeometric2F1(1/3, 1/2, 5/4, z), {0, 1/2 + I/2, 2})"),
    "viz.hyper_sheets": ("hyperSheets", "s = hyperSheets(hypergeometric2F1(1/3, 1/2, 5/4, z), 1)"),
    "viz.hyper_monodromy_figure": ("hyperMonodromyPlot",
                                   "t = hyperMonodromyPlot(hypergeometric2F1(1/3, 1/2, 5/4, z), 1)"),
    "viz.hyper_riemann": ("hyperRiemann", "u = hyperRiemann(hypergeometric2F1(1/3, 1/2, 5/4, z), 1)"),
    "viz.hyper_explorer": ("hyperExplorer", "v = hyperExplorer(hypergeometric2F1(1/3, 1/2, 5/4, z))"),
    "viz.appell_f1_slice": ("appellF1Slice", "w = appellF1Slice(1/3, 1/2, 2/7, 5/4)"),
}
for _e in ENTRIES:
    if _e.name in _WS:
        _al, _ws = _WS[_e.name]
        _e.aliases = sorted(set(_e.aliases) | {_al})
        _e.examples.setdefault("Scripts", []).append("%ws\n" + _ws)
del _e, _al, _ws

# ---- option texts (per option; the docstrings state several in one paragraph)
_TOL = "relative tolerance of the fast path's error estimate; points above it are recomputed by Arb (default 1e-10)"
_THREADS = "worker threads of the fast path (None: automatic for large batches)"
_TITLE = "the figure title (None: generated from F)"
_W = "the figure width in pixels"
_H = "the figure height in pixels"
_XR = "the real-part range (min, max) of the sampled rectangle"
_YR = "the imaginary-part range (min, max) of the sampled rectangle"
_RES = "grid points per axis"
_BASE = "the exact base point of the loops (default: 1/2 for the points 0 and 1)"
OPTION_TEXT = {
    "hypergeom.fast.hyper_fast": {
        "regularized": "True: the regularized form pFq / prod Gamma(b_j) (not for U)",
        "tol": "relative tolerance of the error estimate; points above it go to the fallback (default 1e-12)",
        "fallback": "'arb' (default: recompute failing points by Arb at 64, 128, ... bits), 'flag' (only mark them "
                    "inexact) or 'reference' (Arb for every point)",
        "threads": _THREADS,
        "p": "number of upper parameters (kind 'pfq')",
        "q": "number of lower parameters (kind 'pfq')",
        "max_prec": "the largest Arb precision in bits tried by the fallback before a point is flagged (default 2048)",
        "method": "force one 2F1 route (one of FAST_METHODS; for testing)",
        "certified_limit": "q+1Fq points beyond the disk that the fast routes do not resolve are recomputed by the "
                           "certified planner when there are at most this many (default 64; fallback='arb' only), "
                           "else they stay inexact"},
    "hypergeom.fast.fast_evaluate_batch": {
        "digits": "requested digits, at most 15 (sets tol = 10^-digits unless tol is given; above 15 the function "
                  "returns None)",
        "tol": "relative tolerance of the error estimate (overrides digits)",
        "threads": _THREADS,
        "fallback": "'arb' (default), 'flag' or 'reference', as in hyper_fast"},
    "hypergeom.fast.FastPlanCache": {"maxsize": "the number of parsed heads kept (oldest dropped first; default 4096)"},
    "viz.hyper_complex_plot": {"x": _XR, "y": _YR, "resolution": _RES, "threads": _THREADS, "title": _TITLE,
                               "width": _W, "height": _H},
    "viz.hyper_plot": {
        "x": "the real interval (min, max)", "samples": "number of sample points (default 400)",
        "components": "the lines drawn: any of 're', 'im', 'abs', 'arg' (default ('re', 'im'))",
        "tol": _TOL, "threads": _THREADS, "title": _TITLE, "width": _W, "height": _H,
        "metadata": "a dict of extra entries for the figure's data_context"},
    "viz.hyper_path": {"samples": "FP64 RK4 points per segment of the dense curve between the certified knots "
                                  "(default 10)"},
    "viz.hyper_plane": {
        "x": _XR + " (default: around the path and the singular points)",
        "y": _YR + " (default: around the path and the singular points)",
        "resolution": _RES, "component": "'phase' (domain coloring, default), 'abs', 'logabs', 're', 'im' or 'arg'",
        "digits": "target digits of the certified knots; segments are green at >= digits, amber at >= 60% of them, "
                  "red below",
        "samples": "FP64 points per path segment", "tol": _TOL, "threads": _THREADS, "title": _TITLE,
        "hp": "a precomputed HyperPath (viz.hyper_path) to draw instead of computing one"},
    "viz.hyper_path_values": {"title": _TITLE, "width": _W, "height": _H},
    "viz.hyper_certainty": {"title": _TITLE, "width": _W, "height": _H},
    "viz.hyper_monodromy_figure": {"basepoint": _BASE, "title": _TITLE},
    "viz.hyper_sheets": {"basepoint": _BASE, "loops": "loops k = -loops..loops are drawn (default 2)",
                         "title": _TITLE},
    "viz.hyper_riemann": {
        "around": "the singular point the sheets wind around (default: the branch point)",
        "sheets": "number of sheets (1-5 for method 'lab'; default 3)",
        "component": "the height of the 3D sheets: 're', 'im' (default) or 'abs'",
        "x": _XR, "y": _YR, "resolution": _RES,
        "path": "a continuation path (complex points) lifted onto its sheets",
        "basepoint": _BASE,
        "method": "'lab' (viz.complex_lab with riemann=True on F's elementary closed form), 'transport' (3D sheets "
                  "from the certified monodromy and FP64 transport) or 'auto' (default: the laboratory when "
                  "hyper_simplify finds a closed form)",
        "clip": "the height range (min, max) kept in the 3D view (default: the central range plus a margin)",
        "title": _TITLE},
    "viz.hyper_explorer": {
        "around": "the singular point for the sheets and monodromy panels (default: the branch point)",
        "loops": "loops k = -loops..loops in the sheets panel (default 2)",
        "x": _XR + " of the plane panel", "y": _YR + " of the plane panel", "resolution": _RES,
        "samples": "FP64 points per path segment", "riemann": "True adds the Riemann-sheet panel",
        "title": _TITLE, "width": _W},
    "viz.appell_f1_slice": {
        "x": "the x range of the real slice", "y": "the y range of the real slice",
        "y0": "the fixed y of the complex x-plane panel (|y0| < 1)",
        "resolution": _RES, "component": "the real-slice value shown: 're' (default), 'im' or 'abs'",
        "complex_x": "the real-part range of the complex x-plane", "complex_y": "the imaginary-part range of the "
                                                                                "complex x-plane",
        "tol": _TOL, "threads": _THREADS, "title": _TITLE, "width": _W},
}
for _e in ENTRIES:
    for _k, _v in OPTION_TEXT.get(_e.name, {}).items():
        _o = _e.options.get(_k)
        _e.options[_k] = dict(_o, doc=_v) if isinstance(_o, dict) else _v
del _e

# ---- details for the short records, and the result object of the fast path
_FASTD = ("A thin wrapper of hyper_fast with the kind fixed; options (`regularized`, `tol`, `fallback`, `threads`, "
          "`max_prec`, ...) are passed through. Returns a FastResult; branches as the heads.")
_FIG = "Returns a Figure (`save('name.html')`, `show()`, `to_svg()`, `spec.to_dict()`)."
_MORE_DETAILS = {
    "hypergeom.fast.hyp2f1_fast": [_FASTD, "2F1: cut (1, ∞), continuous from below (as Mathematica)."],
    "hypergeom.fast.hyp1f1_fast": [_FASTD, "1F1 is entire in z; large |z| by DLMF 13.7.2, Re z < 0 by Kummer's "
                                           "transformation."],
    "hypergeom.fast.hypu_fast": [_FASTD, "U: cut (−∞, 0], continuous from above."],
    "hypergeom.fast.hyp0f1_fast": [_FASTD, "0F1 is entire in z; large |z| by the Hankel expansion of I_(b−1)(2√z)."],
    "hypergeom.fast.hyppfq_fast": [_FASTD, "(p, q) = (0, 1), (1, 1), (2, 1) go to the dedicated kinds; q+1Fq beyond "
                                           "|z| = 0.75 by the expansion at infinity or ODE transport; p > q + 1 "
                                           "non-terminating is `unsupported`."],
    "hypergeom.fast.fast_reference": ["hyper_fast with fallback='reference': every point by Arb at a relative "
                                      "radius ≤ 10^−digits, midpoints rounded to double (status `arb`). Used as "
                                      "the oracle of the fast-path benchmarks."],
    "hypergeom.fast.fast_head": ["Parameters must be numeric (exact or closed numeric expressions); the argument "
                                 "may be symbolic. Parameters are returned as complex doubles."],
    "hypergeom.fast.hyper_fast_eval": ["With `z_values` the head's argument must be a symbol; with z_values=None "
                                       "the argument must be numeric. Other options are passed to hyper_fast. "
                                       "Script name `hyperFast`."],
    "hypergeom.fast.hyper_fast_function": ["The callable has the attribute `kind` and accepts arrays; it is the "
                                           "sampling hook of viz.hyper_complex_plot and viz.hyper_plot."],
    "hypergeom.fast.FastPlanCache": ["`plan(expr)` parses a head once (counted in `hits`/`misses`); "
                                     "`evaluate(exprs, **options)` groups heads with numeric arguments by (kind, "
                                     "p, q, regularized) and makes one vectorised hyper_fast call per group."],
    "viz.hyper_plot": ["Points that fail (pole, no method) are gaps. `viz.plot` of a single hypergeometric head "
                       "delegates here.", _FIG],
    "viz.hyper_plane": ["Without `path` the default loop around the branch point is drawn (as viz.hyper_path).",
                        _FIG],
    "viz.hyper_path_values": ["Returns the pair (values figure, argument figure); the argument is unwrapped "
                              "(continuous along the path)."],
    "viz.hyper_certainty": ["The ball radii come from the certified transport at the knots of a HyperPath "
                            "(viz.hyper_path).", _FIG],
    "viz.hyper_monodromy_figure": ["Entries are shown as midpoints, recognized as rationals or rational multiples "
                                   "of 2πi (to 1e−9) where they are; the radii are in the metadata. `basis`: "
                                   "'local' (Frobenius basis at the point) or 'jets' (at the base point).", _FIG],
    "viz.hyper_sheets": ["The values F after k loops come from certified transport along the k-fold lasso; the "
                         "constant step between neighbouring sheets is labelled when it is recognized.", _FIG],
    "viz.hyper_riemann": ["method 'lab' needs an elementary closed form (hyper_simplify); 'transport' works for "
                          "any germ: F_k = e₀ Φ(b → z) T^k Y(b) over the plane slit along rays from the singular "
                          "points.", _FIG],
    "viz.hyper_explorer": ["Panels: plane with path, values, argument, certainty, sheets and monodromy (when F has "
                           "a branch point), Riemann sheets with riemann=True. One linked offline HTML document "
                           "(`save('germ.html')`)."],
}
for _e in ENTRIES:
    _e.details = list(_e.details) + _MORE_DETAILS.get(_e.name, [])
del _e

ENTRIES += [
    entry("hypergeom.fast.FastResult",
          [("FastResult", "the result of the fast path: values, error estimates, statuses and routes per point "
                          "(numpy arrays of the broadcast shape of z).")],
          module=MF, impl=f"{MF}.FastResult", aliases=["FastResult", "FAST_STATUS", "FAST_METHODS"],
          summary="Per-point values, error estimates, statuses and routes of a fast hypergeometric evaluation.",
          details=["`values` (complex128), `error` (absolute estimate; for Arb points the ball radius plus the rounding "
                   "of the midpoint), `status` (indices into FAST_STATUS = fast, arb, inexact, nonfinite, "
                   "unsupported), `method` (indices into FAST_METHODS: exact, direct, pfaff, one_minus_z, inv_z, "
                   "inv_one_minus_z, one_minus_inv_z, ode, asymptotic, kummer, connection, terminating, arb, none, "
                   "planner).",
                   "`ok`: the value meets `tol` (fast or Arb); `certified`: it came from Arb (a certified ball); "
                   "`masked()`: values with NaN where not ok; `counts()`, `method_counts()`, `method_names()`; "
                   "`seconds`, `throughput`.",
                   "Fast points are estimates, not proofs: the estimate covers rounding, truncation and "
                   "cancellation, and the validation corpus never found an actual error above 1.5 times it "
                   "(where above 1e−14)."],
          setup=SETUP,
          examples={"Basic examples": ["r = hyper_fast('2f1', (1/3, 1/2, 5/4), np.array([0.5, 2.0, 1.0]))\n"
                                       "r.ok, r.certified, [FAST_STATUS[s] for s in r.status]",
                                       "list(r.method_names()), r.masked()"]},
          related=["hypergeom.fast.hyper_fast", "hypergeom.fast.fast_evaluate_batch"], guides=G,
          trust="fast points: estimated error <= tol; Arb points: certified"),
]

GUIDE["sections"] = [(h, list(n) + (["hypergeom.fast.FastResult"] if h == "Fast evaluation" else []))
                     for h, n in GUIDE["sections"]]

for _e in ENTRIES:
    if _e.name == "hypergeom.fast.FastResult":
        _e.options = {"kind": "the function evaluated ('2f1', '1f1', 'u', '0f1', 'pfq')",
                      "seconds": "wall time of the evaluation", "params": "the parameters as given"}
        _e.examples["Options"] = ["# filled by hyper_fast; dataclasses.replace makes a modified copy\n"
                                  "import dataclasses\n"
                                  "r2 = dataclasses.replace(r, kind=r.kind, seconds=0.0, params=r.params)\n"
                                  "r2.kind, r2.params"]
del _e
