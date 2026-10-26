# Complex analysis: cuts, paths, sheets and iterated integrals

The complex-analysis layer (Stage 7) is an offline laboratory with editable paths, explicit starting
sheets, rotatable log/power cuts, linked value/history views and numerical
zero/pole exploration. The toolbar retains its three camera buttons. A
Path slider with a compact **2D / 3D surface** selector scrubs the linked views; detailed controls live in **View → Complex
analysis**. Existing wheel zoom, pan, numeric range editing, undo/redo and HTML,
JSON, SVG and PNG exports remain available.
Every function named here has a reference page with its options and executed examples: see the [plotting reference](reference/guide-visualization.md).

The reference generator is [`graphics_complex.py`](../examples/graphics_complex.py).
Its gallery thumbnails and this guide's PNGs are captures of the actual offline
browser renderer, including the vector mathematics. They are regenerated with:

```sh
# Development screenshot dependencies, once, from graphics/:
npm ci
npx playwright install chromium
# From the repository root:
.venv/bin/python examples/graphics_complex.py --output complex-gallery --images docs_external/images
```

The PNG/source hashes and capture dimensions live in `thumbnails/manifest.json`.
For a development environment without Chromium, `--vector-previews` generates
SVG cards from the same 2D renderer. It cannot be combined with `--images`.
Viewing generated HTML needs no Python process, kernel, network or installation.

## Logarithms and square roots

```python
import math
from wolfsymb import symbols, log, rational, viz
z, = symbols('z')
path = [complex(math.cos(2*math.pi*k/24), math.sin(2*math.pi*k/24))
        for k in range(24)]

logarithm = viz.complex_lab(log(z), path=path)
root = viz.complex_lab(z**rational(1, 2), path=path)
root.save('sqrt.html')
```

![Two turns around the logarithm's branch point](images/stage7-log.png)

The left pane shows the complex input plane, domain coloring, path handles and
current position. The right panes show the continued value in the complex value
plane and its imaginary part against path progress. The marker and readout are
sampled along the same trajectory. Domain coloring shows the selected **starting
sheet's pointwise branch**, whereas the right panes follow the **continued value**;
after a loop they can differ at the same input coordinate.

Drag a handle to reshape the path, or focus it and use arrow keys (Shift moves
ten times farther). The foldout provides precise real/imaginary coordinates, a
point selector, add/remove controls, a closed-path switch, **Fit path**, and reset.
For overlapping handles, use the point selector to choose the intended visit. The cursor
is an arc-length fraction snapped to the preceding computed path sample.

For the chosen cut angle `theta`, the initial argument lies in
**(theta, theta + 2π]**, plus `2π * starting_sheet`. The default is `theta=-π`,
with the negative real axis assigned to the upper side. Every log and
noninteger/general power node has an independent integer starting sheet, a
stable compiled node identity, native expression hash and LaTeX formula in the
foldout. The path unwraps their phases in DAG order, so an outer logarithm sees
the continued value of its inner power.

![Square-root sign change after one circuit](images/stage7-sqrt.png)

![Nested log and square-root branch states](images/stage7-nested.png)

Two counterclockwise turns around zero add `4πi` to the logarithm. One circuit
changes the sign of the square root; two return it to the original value.
The nested `log(sqrt(z))` fixture changes by `πi` after one circuit and records
the inner and outer branch states separately. Clockwise paths reverse the
orientation. The reported sheet increment is for the completed portion of the
whole path; the current sheet readout belongs to the scrub position.

Only structurally affine branch arguments receive explicit dashed cut rays and
branch-point markers. For example, `log(z-a)` moves its ray with `a`. A nonlinear
argument can have curved or disconnected preimages of a cut; these are visible
as sampled domain-coloring seams but are not replaced with an invented straight
ray. Known affine denominator zeros also receive singularity markers and
clearance checks, without being called branch cuts.

```python
z, a = symbols('z a')
lab = viz.complex_lab(log(z-a)-log(z+a),
                     parameters={a: viz.slider(.5, 1.5, value=1)})
```

![Two independent log cuts with a local native parameter](images/stage7-two-cuts.png)

![Compact branch, sheet and path controls](images/stage7-controls.png)

Supported native continuation heads are arithmetic, powers, log, exp, sin, cos,
tan, sinh, cosh and tanh. Nonholomorphic projections, predicates and piecewise
expressions, inverse trigonometric functions, unknown heads and callbacks are
rejected explicitly. A working principal-value evaluator alone is insufficient
to claim a continuation adapter. Basic Re/Im/Abs/Arg and domain-coloring plots
remain available through the Stage 3 APIs.

## Optional 3D Riemann sheet view

Choose **3D surface** beside the Path slider. The input pane becomes an orbitable
sheet view while the value plane, history, scrubber and readout remain linked.
Drag to orbit, scroll/pinch or use **+ / −** to zoom, and Shift-drag to pan.
**Reset view** restores the camera and input ranges. The existing numeric x/y
range fields crop the input region; **Fit path** fits its extent. Path points
can still be edited precisely in the foldout; return to 2D to drag handles.

The compact **Re / Im** switch beside **3D surface** selects the plotted height
directly, with **Im** selected by default. The matching **View → Complex analysis
→ Surface height** menu also offers `|f(z)|`. The horizontal coordinates are `Re z` and `Im z`;
color encodes the phase of `f`. This is a three-dimensional *component graph*
of a complex surface in four real dimensions. Different sheets can project to
the same height, especially for absolute value. No artificial sheet offsets are
added. Colored key/fill/rim lights reveal the sampled shape. The orange path has
a white halo, and both the curve and its marker respect sheet occlusion. Nearer
opaque sheets hide the portions behind them as the camera rotates. A small
depth bias prevents flicker where the path lies on its own sampled sheet. The
vector fallback and SVG exports split the path at depth-visibility changes;
browser PNG and Raster SVG retain the depth-buffered GPU view.

```python
surface = viz.complex_lab(log(z), path=path, riemann=True,
                          height_component="im", sheet_count=3)
surface.save('log-sheets.html')
```

![Upper sheet hides the rear path and marker in the real-part view](images/stage7-riemann-occlusion.png)

![Two connected square-root sheets and the lifted continuation path](images/stage7-riemann-sqrt.png)

![Logarithm sheets, with the path rising on successive turns](images/stage7-riemann-log.png)

A single log/power node with a structurally affine argument uses a connected
polar mesh around its branch point. Phase is unwrapped through successive turns,
so crossing the selected cut joins to the next sheet. The sheet window is chosen
from the whole path's visited states, independently of the scrub position.
**Surface sheets** selects one to five turns; pure rational powers cap this at
the detected period (up to denominator eight), so square root has two sheets.
The logarithm has infinitely many sheets; the display is a bounded window.
A small radial hole avoids the singular point itself.

Multiple or nonlinear branch nodes use sampled Cartesian patches from the
starting state, visited branch vectors and neighboring states, up to the
selected count. Triangles bridging detected phase seams or sampled denominator
zeros are omitted. Sampled patches with numerically coincident complex values
are merged and their alias vectors recorded. This does not establish a global
branch equivalence or enumerate every sheet. The multi-cut example therefore
shows patches rather than claiming a connected global atlas.

![Sampled sheet patches for two independent log cuts](images/stage7-riemann-two-cuts.png)

For GPL/HPL adapters, the continued suffix system supplies first and second
complex derivatives. The view displays a narrow **local continuation ribbon ·
quadratic approximation** around the path, with width limited by distance to
the letters. It is not a global GPL Riemann surface. The ribbon center and the
lifted path use the actual continued samples; off-path values use the local
quadratic approximation without an enclosure or a certified truncation bound.

![Explicitly local quadratic ribbon around a continued dilogarithm path](images/stage7-riemann-hpl.png)

Scrubbing updates the marker and charts without rebuilding the GPU meshes or
resetting the camera. Geometry and projected-vector caches exclude the scrub
position and camera. The pane shares the existing four-context GPU pool;
offscreen panes can fall back to projected vectors, context loss is recoverable,
and WebGL is optional. Camera, component, sheet count and view choice survive
JSON/HTML snapshots, undo/replay and composed-document export.

Browser **PNG** and **Raster SVG** retain the actual lit GPU surface (plus vector
math in Raster SVG). Ordinary **SVG**, Python PNG/PDF and fallback views use
projected vector triangles: painter depth sorting and shading can differ from
WebGL. Raster metadata explicitly names `complex:riemann`; the 2D domain-color
PNG is absent in 3D mode. Original scene annotations remain in the 2D view.

Sampling is bounded: at most 20 radial cells × 48 angular cells per displayed
turn, or 28 × 28 cells per Cartesian patch. GPL ribbons use at most 257 rows and
five samples across. Surface heights beyond ±1e6 are omitted; the plotted height
range fits the inner 98% of mesh samples plus all path heights within that bound. Cropped
features, holes and sampled seams do not certify a topology. Diagnostics retain
bounds, sampling counts, skipped cells, sheet aliases and numerical warnings.

## Zero and pole estimates

**Find zero/pole candidates** scans the current complex-plane viewport. Cells use
counterclockwise boundary phase winding at successively finer sampling, bounded
subdivision and local Newton refinement of `f` or `1/f`. Positive net order marks
a zero candidate; negative net order marks a pole candidate. The rational
fixture finds two simple zeros and one double pole. Its location/residual tests
use the known fixture positions, rather than equating a small drawing marker
with an exact root.

![Two zero estimates and a double-pole estimate](images/stage7-zeros-poles.png)

These are **numerical net-order candidates**, not certified root counts. A zero
and pole can cancel in the same cell. Rapid phase changes, small features,
roots on cell boundaries, ill-conditioned multiplicities, and unresolved branch
seams can prevent detection. Ambiguous cells, exhausted work budgets and
residuals are reported. Refining or zooming may reveal additional candidates;
an empty scan does not prove absence. GPL/HPL scanning is disabled because a
pointwise branch over a region cannot be inferred from one continuation path.

## Core-seeded HPL and GPL continuation

The existing core already evaluates harmonic and Goncharov polylogarithms.
`gpl_continuation` obtains the chosen word and every suffix at a nonsingular
base using `wolfsymb.polylog.G_batch` in Arb. The browser then integrates the
triangular differential system:

```text
d G(a_i, ..., a_n; z) / dz = G(a_(i+1), ..., a_n; z) / (z-a_i)
G(empty; z) = 1
```

`hpl_continuation` accepts HPL a-notation letters `-1, 0, 1` and uses
`H(w;z) = (-1)^count(1) G(w;z)`. It inherits the core's seed branch convention;
the exported seed metadata names the backend, requested digits, source identity
and rounding. No new core evaluator is required for these adapters. Float coordinates and
letters are passed to the core at their exact binary values.

```python
adapter = viz.hpl_continuation([0, 1], base=.4+.2j, digits=30)
lab = viz.complex_lab(adapter,
                     path=[.4+.2j, .7+.4j, 1+.7j, 1.5+.3j],
                     closed=False)
lab.save('li2-path.html')

gpl = viz.gpl_continuation([1+.4j, -.6], base=.4+.2j)
```

![Li2 represented by H(0,1), continued around one](images/stage7-hpl.png)

![GPL with a complex letter](images/stage7-gpl.png)

The first path point is the fixed core seed anchor. Other points remain editable.
Letters and seed data are fixed; construct a new adapter to change them. GPL/HPL
state is the continued vector of suffix values, rather than one universal sheet
integer. The inspector/export metadata retains the current suffix vector and
the path needed to reproduce it. A rotatable principal cut and independent
integer-sheet switch are therefore unavailable for these adapters.

The local integrator uses adaptive step-doubled RK4 with a reported error
estimate. Core balls are rounded to complex float64 before export, and the
browser does **not** retain a ball enclosure. The error estimate is not a global
rigorous error bound. The acceptance fixtures compare open-path endpoints with
independent core GPL values and check the known Li2 monodromy around one.
The research examples display the path and values without pretending to provide
a pointwise domain-coloring atlas on all of the GPL's sheets.

## Composition, replay and export

```python
comparison = viz.grid([root, logarithm], columns=1, width=1132, height=1450,
                      names=['Square root', 'Logarithm'])
comparison.save('comparison.html')
```

![Two independently editable laboratories](images/stage7-comparison.png)

Each laboratory owns its linked input/value/history panes. Grids preserve
independent paths and expose the active panel's scrubber and foldout through
the shared controls. Laboratory panels require at least **760 × 600 pixels**;
small layouts fail with an explicit instruction to enlarge the grid. `overlay`
rejects laboratories rather than silently merging incompatible continuation
states. Standard scene annotations can be added with `with_primitives`; they
draw above the background and use the path as a label-placement obstacle.

HTML/JSON snapshots retain paths, cut angles, starting sheets, scrub position,
parameters, cameras and bounded undo/replay. SVG retains vector path geometry,
cut rays, markers and MathJax glyphs, with an explicitly declared embedded PNG
domain-coloring layer. Browser PNG captures the current view. The appended
complex-analysis manifest records numerical methods, state, diagnostics and
source configuration. On narrow screens, controls remain readable and the
linked plot area scrolls horizontally.

## Budgets and numerical limits

| Item | Bound |
|---|---|
| Source specification | 1 MB, including the existing bounded replay journal |
| Native continuation | One complex variable, 128 instructions, 16 log/power branch nodes |
| Path | 2–32 control points; coordinates, letters and seed components within ±1e6 |
| Starting sheet | Integer −16 to 16 for each branch node |
| GPL/HPL | 1–6 fixed letters and suffix seeds; 16–100 requested seed digits |
| Continuation | At most 4096 step attempts and stored samples; recursion depth 12 |
| Singularity clearance | Default 1e−5 in world/argument coordinates |
| RK4 tolerance | Default 1e−7, checked against step-doubling estimates |
| Domain-coloring tile | 32–128 cells per axis; 32 during interaction previews |
| Zero/pole scan | 6–24 initial cells per axis, bounded refinement, 30,000 evaluations and at most 128 recorded unresolved boxes |
| Derived caches | Six paths, four coloring tiles, four scans, three sheet geometries and three projected sheet views per worker/runtime instance |

Workers are canceled on superseding edits and every result is fenced by view
revision. Path results are cached independently of scrub position and viewport;
coloring and scans have their own bounded keys. A path stops on detected invalid
values, known singularity clearance, unresolved phase/integration steps or
budget exhaustion; its last valid value is displayed instead of connecting
across the gap. Finite sampling cannot guarantee that every singularity or rapid
phase excursion has been detected. No completeness, topology, global analytic
continuation or certification claim is made.

The machine-readable validation record is
[`visualization-stage7-acceptance.json`](visualization-stage7-acceptance.json).

## Hypergeometric germs

The browser evaluator has no hypergeometric heads (`viz.complex_plot(hypergeometric2F1(...))` refuses them), so
hypergeometric functions get data-sampled views built on the fast double-precision path
(`wolfsymb.hypergeom.fast`, Arb fallback, an error estimate and a status per point) and on the engine's certified
continuation: `viz.hyper_complex_plot` (principal branch, singular points with local exponents, principal cuts),
`viz.hyper_plane` / `viz.hyper_path` (a `ContinuationPath` with its winding word, segments colored by the certified
ball radius), `viz.hyper_path_values`, `viz.hyper_certainty`, `viz.hyper_sheets` (values after k loops),
`viz.hyper_monodromy_figure`, `viz.hyper_riemann` (this laboratory's Riemann view when the function has an
elementary closed form such as 2F1(1,1;2;z) = −log(1−z)/z, else transported 3D sheets), `viz.hyper_explorer` (all
of them in one document) and `viz.appell_f1_slice`. See [hypergeometric-visual.md](hypergeometric-visual.md).

```python
from wolfsymb import symbol, hypergeometric2F1, viz
z = symbol("z")
viz.hyper_explorer(hypergeometric2F1(1, 1, 2, z)).save("germ.html")
```
