# Web-first graphics

WolfSymb's graphics system (`wolfsymb.viz`, and the plotting builtins of `.ws` scripts) provides offline
2D/3D plots, algebra diagrams and local numeric controls. It needs no plotting server, Wolfram kernel,
Python process, CDN, TeX installation or font download after the HTML has been created. A figure is an
immutable value (`viz.Figure`) holding a canonical JSON specification; nothing is rendered until it is
shown, saved or displayed in a notebook.

## Where to find what

| Topic | Page |
|---|---|
| Every `viz.*` function and plotting builtin: usage, options, executed examples | [Plotting reference](reference/guide-visualization.md) (e.g. [`plot`](reference/plot.md), [`viz.Figure`](reference/viz.Figure.md)) |
| Plotting from `.ws` scripts and `wolfsymb run --figures` | [Plotting from scripts](#plotting-from-scripts) below, [release guide](visualization-release.md) |
| Primitives, annotations, composition (overlay, grid, inset, colorbars) | this page: [Stage 1](#stage-1-graphic-primitives-and-scene-objects), [composing figures](#composing-figures-stage-2) |
| Density, contours, regions, vector fields, supplied data, statistics, maps, complex plots | [Scientific 2D guide](visualization-2d.md) |
| Selectors, locators, probes, linked selection, animation | [Local interaction](visualization-interaction.md) |
| Surfaces, parametric curves and surfaces, meshes, 3D primitives, cameras | [3D guide](visualization-3d.md) |
| Clipping, slices, implicit surfaces, 3D vector fields, volumes | [Advanced 3D](visualization-advanced3d.md) |
| Branch cuts, paths, Riemann sheets, HPL/GPL continuation | [Complex analysis](visualization-complex.md) |
| Expression DAGs, tensor networks, rewrite and proof histories | [Algebra and proof views](visualization-algebra.md) |
| Hypergeometric functions: fast sampling, cuts, sheets, monodromy | [Hypergeometric visual analysis](hypergeometric-visual.md) |
| Large data, core numeric services (Arb samples, enclosures), WASM, notebooks, publication | [Scale and release](visualization-release.md) |
| Plots from Mathematica (`WPlot`, `WPlot3D`, ...) | [WolfSymb in Mathematica](mathematica.md) |
| Development history and acceptance records | [roadmap](visualization-roadmap.md), [Stage 3 coverage](visualization-stage3.md) |

```python
from wolfsymb import symbols, sin
from wolfsymb import viz

x, a, b = symbols('x a b')
fig = viz.explore(
    sin(a*x)/(1+b*x*x), x=(-8, 8),
    parameters={a: viz.slider(.2, 5, value=1.5),
                b: viz.slider(0, 2, value=.25)},
    title=r'f(x;a,b)=\frac{\sin(ax)}{1+b x^2}',
    xlabel=r'x', ylabel=r'f(x;a,b)',
)
fig.show()                    # opens a local HTML file
fig.save('figure.html')        # self-contained, interactive, offline
fig.save('figure.json')        # canonical immutable VisualSpec
fig.save('figure.svg')         # vector curves and vector math glyphs; needs Node
```

The browser offers parameter sliders, pointer pan/zoom, keyboard arrows and
plus/minus, reset, fit-y, legend toggles, hover, click-to-inspect, SVG/JSON/HTML download
and 2x PNG download. JSON and HTML downloads capture current parameters and axis ranges;
legend visibility, pinned probes, row selection and undo/replay history are preserved.
Transient hover is omitted. The [local interaction guide](visualization-interaction.md)
covers selectors, bounded locators, linked selection, animation and cancellable workers.
All controls remain usable after Python and any notebook kernel have stopped.
`quality='preview'` chooses the lower sampling budget for initial/static render;
slider drag uses preview then adaptive refinement.

`fig` displays through standard notebook MIME in hosts that support sandboxed
frames and scripts, with optional vector fallback. The shipped Wolfbook adapter
shows a verified SVG preview and links to the offline interactive viewer.
[The release guide](visualization-release.md) covers direct core script plotting,
packed data, numeric services, host boundaries and reproducible publication.

## Plotting from scripts

The script builtins `plot`, `plot3d`, `densityPlot`, `contourPlot`, `parametricPlot`, `listPlot`,
`samplePlot`, `enclosurePlot`, `gridPlot`, `overlayPlot`, `expressionGraph`, `tensorNetwork`, `savePlot`
and `publishPlot` call the same functions. A range is `{x, a, b}` (or the binder `plot[x : a .. b](f)`),
options are string rules, and controls are `"parameters" -> {a -> slider(lo, hi, value)}`:

```ws
f := plot(sin(a x), {x, -6, 6}, "parameters" -> {a -> slider(1/5, 5, 3/2)}, "title" -> "sine")
g := plot3d(sin(x) cos(y), {x, -3, 3}, {y, -3, 3})
savePlot(gridPlot({f, g}), "figures.html")
```

`wolfsymb run --figures file.ws` publishes every figure of a script beside it, with an index page. The
Python names are `wolfsymb.plot` (= `viz.plot`), `viz.surface`, `viz.density`, `viz.contour`,
`viz.parametric`, `viz.list_plot`, `sample_plot`, `enclosure_plot`, `viz.grid`, `viz.overlay`,
`viz.expression_graph`, `viz.tensor_network`, `Figure.save` and `Figure.publish`.

## Supported mathematics

Curves and fields are compiled to a small bounded program and evaluated in float64 in the browser. The
heads it evaluates are real and complex constants, sums, products, powers, `exp`, `log`, `sin`, `cos`,
`tan`, `sinh`, `cosh`, `tanh`, the inverse trigonometric and hyperbolic functions, `atan2`, `abs`, `sign`,
`floor`, `ceil`, `min`, `max`, `piecewise` with comparisons and logic, and `re`, `im`, `arg`,
`conjugate` for complex views (`viz.function_support()` lists the coverage of every head). The source
must be a native WolfSymb expression.

Other heads fail at construction with "no kernel-free evaluator": special functions (Bessel, Airy,
`gamma`, `erf`, elliptic integrals, `zeta`, polylogarithms, ...) and also `sec`, `csc`, `cot`, `sech`,
`csch`, `coth` (write `1/cos(x)`, ...). Plot those with `sample_plot` / `samplePlot` (core Arb point
samples) or `enclosure_plot` / `enclosurePlot` (certified boxes); see the
[release guide](visualization-release.md#existing-core-numeric-services). Hypergeometric heads
(`hypergeometric2F1`, `hypergeometric1F1`, `hypergeometricU`, `hypergeometric0F1`, `hypergeometricPFQ`)
are the exception: `viz.plot` and `viz.complex_density` of a single such head are sampled in Python by
the FP64 fast path with error estimates ([hypergeometric visual analysis](hypergeometric-visual.md)). Axis/control bounds may be numerical values or native real
constants such as `-pi` and `2*pi`; bounds are converted to float64 at creation. Parameters are keyed by native symbols; fixed numeric
parameters do not get a slider. Use `variable=x, domain=(-3,3)` when a named
range could be ambiguous between symbols with different assumptions.

```python
x = symbols('x')[0]
hole = viz.plot((x*x-1)/(x-1), x=(-3,3))
hole.diagnostics()             # samples, exclusions, unresolved regions, warnings
# Explicit cancellation discards the original expression's restriction:
from wolfsymb import cancel
viz.plot(cancel((x*x-1)/(x-1)), x=(-3,3), exclusions=[1])
```

Reciprocal/log/power guards retained in the native tree are included in the
spec. Affine boundaries and numerically located sign changes split geometry.
A hollow marker means an excluded point with an estimated finite limit; it is
not a certified removable-singularity classification. Adaptive gaps and amber
bands indicate unresolved intervals. Guard detection is incomplete for arbitrary
nonlinear expressions and repeated roots. Samples are float64, not Arb balls;
they cannot certify topology, identity or global domain completeness. Overflow
and values outside the drawing range `|y| <= 1e100` are omitted with diagnostics.
Unsupported heads fail explicitly rather than executing code or contacting a kernel.

## Labels and export

`title`, `xlabel`, `ylabel`, and per-curve `labels=[...]` accept bare LaTeX (or
single-dollar-delimited LaTeX). MathJax's restricted base/AMS packages generate
SVG paths; arbitrary HTML, external resources, links and TeX package loading are
not allowed. Themes: `paper`, `explore`, `talk`, `dark`.

The interactive HTML is approximately 1.7 MB because it embeds its renderer and
math glyph machinery. SVG includes a source/export manifest in `<metadata>`;
2D geometry and math remain vector. Mathematical glyphs are paths, not editable
text. Tick labels are ordinary SVG text. Optional PDF and PNG export:

```sh
uv pip install 'wolfsymb[viz-export]'
```

```python
fig.save('figure.pdf')  # Node + CairoSVG/native Cairo; vector-first
fig.save('figure.png')  # Node + CairoSVG/native Cairo; raster
```

PDF/PNG saves include an adjacent `.manifest.json` with the source, sampling
settings, fonts and rasterization information. CairoSVG may require a system Cairo library. Without Node, use HTML and the
browser's SVG/PNG buttons. Without CairoSVG, SVG remains available.

## Development

Python consumes prebuilt, versioned bundles in `python/wolfsymb/viz/_assets`;
users do not need npm. Rebuild after TypeScript changes:

```sh
cd graphics
npm ci
npm run typecheck
npm test
npx playwright install chromium
npm run test:browser
node benchmark.mjs
```

`npm test` rebuilds the browser and Node bundles. Commit generated bundles with
source changes so Python and browser behavior agree. The MathJax license/third-party notices
and dependency inventory ship alongside them. Use the source lockfile for exact
transitive dependency versions.

See [ADR VIS-001](adr/visual-system-001.md) for the audited interface mapping,
limits, guarantees and remaining plan items. Run `examples/visual_system.py` to
produce the slider example plus hole, pole, oscillation and multi-curve figures.

## Stage 1: graphic primitives and scene objects

```python
from wolfsymb import viz, symbol, sin

shape = viz.group([
    viz.rectangle((-1, -.5), (1, .5), fill='#dcefe9', stroke='#168574'),
    viz.text(r'\alpha_1', (0, 0), font_size=22),
], transform=viz.translate(1, 1) @ viz.rotate(.3))

scene = viz.graphics([
    viz.circle((0, 0), 1, stroke='#3067c9', width=2),
    viz.point((0, 0), size=5),
    shape,
], x=(-3, 3), y=(-2, 3), aspect='equal')
scene.save('scene.html')
scene.save('scene.svg')

x = symbol('x')
curve = viz.plot(sin(x), x=(-6, 6))
marked = curve.with_primitives(
    viz.point((0, 0), name='Marked zero', id='zero'),
    viz.annotation(r'\sin(0)=0', target=(0, 0), position=(2, .9),
                   stroke='#b94d31'),
)
```

`graphics`, `Primitive`, `Style` and `Transform` are immutable values. Reusing a
primitive creates distinct instances when path identities are assigned to a
figure. Explicit `id=` values must be unique throughout the scene. IDs survive
JSON round trips and camera changes. `with_primitives` adds annotations without
changing the original curve figure or its expression provenance.

| Constructor | Geometry |
|---|---|
| `point(position)` | Point with `size` as marker radius |
| `line(points)` | Open polyline |
| `arrow(start, end, head_size=10)` | Line with a filled arrowhead |
| `polygon(points)` | Closed polygon, optionally filled |
| `rectangle(lower, upper)` | Rectangle from opposite corners |
| `circle(center, radius)` / `disk(center, radius)` | Exact circular boundary / filled disk |
| `ellipse(center, radii)` | Exact ellipse; shear and reflection are supported |
| `bezier(points)` | Quadratic (3 points) or cubic (4 points) Bézier |
| `path(commands)` | Typed `M`, `L`, `Q`, `C`, `Z` path commands |
| `text(label, position, math=True)` | Vector LaTeX or escaped plain text |
| `annotation(label, target, position=None)` | Label and arrow placed together around a fixed target |
| `image(bytes_or_path, lower, upper)` | Embedded PNG/JPEG/WebP, stretched to its extent |
| `group(primitives)` | Nested style, transform and clipping scope |

Common options: `name`, `id`, `metadata`, `style=viz.style(...)`,
`transform=...`, `clip=(xmin,ymin,xmax,ymax)`, and a top-level
`coordinates='data'|'panel'|'pixel'`. Nested nodes inherit their group's frame.
Data coordinates follow pan/zoom. Panel coordinates use `[0,1]` with the origin
at the plot rectangle's lower left. Pixel coordinates start at the SVG viewport's
upper left. Text `offset=(dx,dy)` uses positive-right, positive-down pixel offsets.

Style options: `stroke`, `fill`, `width`, `opacity`, `dash`, `linecap`, `linejoin`,
`size`, `font_size`. Colors are hexadecimal or named CSS colors. Styles inherit;
opacity multiplies through groups. Strokes, markers, arrowheads and text sizes
use SVG viewport pixels and remain fixed during camera zoom; host CSS scaling
applies to the entire SVG. Text stays upright while its anchor follows transforms.
`translate`, `rotate` (radians), `scale` and `Transform((a,b,c,d,e,f))` compose
with `@`, applying the rightmost transform first. Clip rectangles are local to
the node and follow its transform. `clip_to_view=False` permits annotations in
the figure margins. `axes=False` suppresses axes and the grid.

Scene figures use VisualSpec v2; v1 curve figures remain supported. The v1 and
v2 JSON schemas are in `graphics/visualspec.schema.json` and
`graphics/visualspec-v2.schema.json`. Runtime validation additionally bounds a
scene to 512 nodes, nesting depth 16, 16,384 coordinates, and a 1 MB figure.
Images are embedded data, never external URLs or active SVG. Each image is at
most 250 KB / 4 million pixels / 4096 pixels per dimension; the scene has a
16-million-pixel aggregate image budget. Raster IDs are recorded in SVG/PDF
manifests; vector geometry and math are preserved around those images.
User-drawn geometry is tagged `user_geometry`, not sampled evidence or proof.

Run `examples/graphics_primitives.py --output /path/to/gallery` for all primitive
families and an annotated native expression. A geometric diagram built from groups is one panel; for
several plots side by side, overlays, insets and shared axes use the composition functions below.

## Minimal interactive controls

The visible controls are **−**, **+**, **↺**, **View**, and **Export**. Wheel
zoom follows the pointer; dragging pans; double-click, Home or ↺ restores the
initial view. Keyboard plus/minus and arrow keys also work.

**View** opens a small popover with x/y minimum/maximum bounds, Apply, Fit y,
and an Equal scale checkbox. Enter applies bounds; Escape dismisses edits.
Invalid or excessively narrow ranges leave the camera unchanged and show a
local error. Equal scale may expand a requested range to fit the viewport;
uncheck it for independent exact x/y ranges. The fields reflect the ranges
actually rendered. Pending edits are retained during plot refinement.

**Export** holds SVG, PNG, JSON and offline HTML. Browser snapshots preserve
actual ranges, equal-scale state and parameter values; v1 curves are upgraded
to v2 when exporting a browser snapshot. Primitive images are identified as
raster layers in SVG/PDF manifests. No kernel is needed for these controls.

## Automatic annotation placement

Use `viz.annotation(label, target, position=...)` for a label with an arrow.
The renderer places the complete callout together: it checks both the text box
and the arrow corridor (including space for the arrowhead) against visible
curves, geometry, other labels and previously placed arrows. It can switch sides
of the target when necessary. The arrow begins 6–9 pixels from the text box and
aims at the unchanged target, ending `target_gap=8` pixels short of it. Contact
within a small area around the target is expected when marking a curve point;
crossings elsewhere are penalized. `head_size=10` controls the arrowhead size.
Omit `position` to begin with a `(64, -48)` pixel offset from the target, or set
`offset=(dx, dy)` explicitly. The target and preferred label position use the
node's coordinate frame and transform. `placement='fixed'` fixes the label while
keeping the arrow attached. Separate `viz.arrow` and `viz.text` primitives retain
their independent meanings; use an annotation when they should move together.

Data-coordinate `viz.text(...)` defaults to `placement='auto'` and tries nearby screen-space positions to
avoid visible curve segments, geometry strokes, and other labels. Math labels
use the actual MathJax SVG dimensions. Plain-text bounds are conservative font
estimates. The deterministic candidate search preserves the requested position
when it is clear, reserves explicitly fixed labels first, and penalizes overlap,
clipping and displacement. It recomputes after camera/parameter changes and is
shared by the browser and SVG/PDF exporter. No extra toolbar controls are needed.

Panel/pixel labels default to fixed placement so camera changes preserve their
screen anchors; use `placement='auto'` to opt them into collision avoidance.
Use `placement='fixed'` when the exact location is intentional. Original positions
and offsets remain part of the immutable scene; automatic placement does not
change the mathematics or move an annotation's source coordinates. Computed
boxes and remaining conflicts appear in `diagnostics()['label_layout']` and the
SVG export manifest, including arrow endpoints and `leaderConflicts` for callouts.
Labels can still overlap in crowded scenes: this is a bounded
greedy layout heuristic, not a guarantee of a global solution. It avoids strokes,
not the interior of every filled shape, so labels may intentionally sit inside
boxes and diagrams. Geometry curves used for collision detection are sampled.

Curve hover tooltips and mathematical text hovers use the same offline vector
math typesetter as the plot. Values and trust notes remain separate readable
text. Tooltips test nearby positions against curves, geometry and annotation
boxes, while staying within the browser viewport.
Figure and scene SVGs use accessible labels without native browser title
tooltips, which would display raw LaTeX and duplicate the custom hover interface.

## Composing figures (Stage 2)

```python
from wolfsymb import viz, symbols, sin, cos
x, a = symbols('x a')
controls = {a: viz.slider(.25, 3, value=1)}
s = viz.explore(sin(a*x), x=(-6, 6), parameters=controls)
c = viz.explore(cos(a*x), x=(-4, 4), parameters=controls)

both = viz.overlay(s, c)                    # one coordinate system
linked = viz.grid([s, c], sharex=True, sharey=True,
                  names=['Sine', 'Cosine']) # two linked cameras, one slider
zoom = viz.inset(s, viz.plot(sin(x), x=(-.8, .8)))
linked.save('linked.html')                  # offline, no live Python/kernel
linked.save('linked.svg')
linked.save('linked.pdf')                   # optional CairoSVG dependency
```

`overlay(*figures)` creates a normal v2 leaf figure. Independent variables bind
by coordinate position; `variable='identity'` requires the same native symbol.
Source expressions, hashes and contexts are retained, and `overlay_sources`
records input/layer/scene identity mappings. Scene and curve IDs are namespaced.
Domains are united; if any y range is automatic the combined y range remains
automatic. Overlay accepts at most eight curves, matching the leaf figure budget.
Add annotations to a leaf before putting it into a document.

`grid(figures, columns=2)` accepts a flat list or rectangular nested rows, with
`None` for an empty cell. `width` and optional `height` describe the complete
export, including guides. `gap=16` sets spacing; `names` supplies short panel
names for the compact selector. A grid can contain another grid or an inset;
construction flattens the layout while preserving bindings, links and scoped
colorbars. Regular panels require at least 240×200 pixels; compact inset panels
require 160×140. Enlarge the layout when nesting would make a panel smaller.

`inset(base, detail, bounds=(.55,.08,.4,.55))` positions the detail using
`(left, bottom, width, height)` fractions of the base plotting rectangle.
Its camera is independent. The inset counts as an opaque obstacle when placing
parent annotation labels and arrows. Compact axes leave room for typeset axis
labels. Insets intentionally cover the underlying drawing; annotation targets
covered by an inset may leave unavoidable conflicts, reported in diagnostics.

`sharex` and `sharey` accept `True`, `False`, `'row'` or `'column'`. Initial shared
ranges cover the member panels; wheel zoom, drag pan, keyboard controls, range
edits, Fit y and reset propagate along declared links. Nested insets are excluded
from newly requested grid links. Shared axes use `aspect='auto'`; equal scaling
remains available for independent panels. The single toolbar operates on the
selected panel; clicking, focusing or wheel-zooming a panel selects it.

Compatible native parameters share a single control by default. Sharing uses
symbol/context identity, not printed names. A reused identity with different
bounds, value, step or fixed policy raises an error. Set
`shared_parameters=False` on an overlay or layout to isolate controls instead.
Independent controls remain independent when their document is nested. Snapshot
exports retain actual ranges, active panel, parameter values and hidden layers.

`legend='shared'` creates a combined vector legend with consistent colors for
repeated sources; clicking or keyboard-activating an entry toggles its target
curves. `legend='panel'` puts legends in individual panels, and `'none'` omits
them. A compact inset uses its title as the curve guide. Legend visibility
survives JSON/HTML export. Colors and source identities remain panel-qualified.

```python
scale = viz.colorbar(-1, 1, label='u',
                    colors=('#3067c9', '#f7f9fc', '#b94d31'))
document = viz.grid([s, c], colorbars=[scale])
```

Colorbars declare continuous, piecewise-linear scalar color mappings. Use
`panels=['panel:0']` to scope a bar to particular document panel IDs; an empty
scope means shared. Colorbars are vector SVG gradients with numeric ticks and
LaTeX labels. They describe the caller's color mapping; they do not infer scalar
values from line colors. Scientific plot families (density, contour, heatmap, ...) draw their own
colorbars from their color scales (`show_colorbar`, `colors`, `color_range`); `viz.colorbar` declares an
additional one. At most four declared bars are supported per document.

Layouts use `wolfsymb.visual/3`; v1/v2 leaf figures remain unchanged and readable.
The v3 JSON Schema is `graphics/visualspec-v3.schema.json`. Runtime validators
also enforce binding signatures, complete/unique parameter targets, disjoint
camera groups per axis, rectangle fit and aggregate budgets: at most 16 panels,
64 curves, 64 controls, 2048 scene nodes and 1 MB of JSON. SVG IDs are scoped for
every panel, including clips and gradients. Exports use the same renderer as the
browser and report panel-qualified raster layers. Browser PNG export caps its
canvas at 16 megapixels; PDF uses the existing optional CairoSVG exporter.


## Stage 3: scientific and supplied-data 2D plots

The [scientific 2D guide](visualization-2d.md) documents the implemented
constructors, mathematical definitions, interaction, examples and sample images.
Scientific leaf specs use v4 and compose inside v3 documents alongside existing
v1/v2 figures. Dense field/LIC layers are declared raster images; paths, axes
and math glyphs remain vector. The reference generator is
[`graphics_2d.py`](../examples/graphics_2d.py).

## Stage 4 local interaction

See [visualization-interaction.md](visualization-interaction.md) and
`examples/graphics_interaction.py` for portable selectors, locators, probes,
linked row identities, animation, undo/redo and replay. Interactive leaf renders
use offline Blob workers with hard cancellation, request/revision fencing and
bounded cache reuse. One compact Interact menu holds the additional tools.

## Stage 5 core 3D

See [visualization-3d.md](visualization-3d.md) for native-expression surfaces,
parametric curves and surfaces, meshes, point clouds and 3D primitives. V5 leaves
compose with 2D leaves in V3 documents. The bundled Three.js viewer supports
orbit, pan, zoom, perspective/orthographic projection, editable bounds, picking
and offline vector math. Vector SVG uses projected geometry; raster SVG records
the GPU view with explicit raster-layer metadata. Context loss falls back to
vectors and restoration retains the current state. Runnable examples are in
`examples/graphics_3d.py`.

## Stage 6 advanced 3D

The [advanced 3D guide](visualization-advanced3d.md) documents arbitrary clipping
and mesh sections, scalar slices, sampled implicit surfaces, batched vector
fields, RK4 streamlines, native/supplied volumes, shared color scales and
composed GPU exports. View → Fields & sections provides local controls with
undo/replay and portable state. GPU volume projections have explicitly labeled
scalar-slice previews in vector output. The 13-page reference gallery is
`examples/graphics_advanced3d.py`.

## Stage 7 complex analysis

The [complex-analysis guide](visualization-complex.md) documents the offline
cut/path laboratory, independent log/power sheet state, linked value/history
views, numerical zero/pole scans and adaptive core-seeded HPL/GPL continuation.
One Path scrubber and a folded View → Complex analysis menu retain the compact
interface. Cameras, parameters, paths, cuts and replay survive standalone and
composed exports. The twelve-page gallery is `examples/graphics_complex.py`;
fourteen sample images and numerical limits are included in the guide.

The Path row also offers **3D surface**: connected affine log/power sheets,
sampled multi-cut patches and labeled local GPL/HPL ribbons, with a linked path
marker, persistent orbit/zoom, selectable Re/Im/Abs height and actual GPU raster
exports. See the complex-analysis guide for representation and sampling limits.


## Stage 8 algebra and proof views

The [algebra guide](visualization-algebra.md) documents shared expression DAGs,
ordered typed tensor ports, prepared canonical/symmetry views, structural rewrite
comparisons, recorded proof histories and strategy timelines. Select nodes for
LaTeX/source inspection, collapse expression subtrees and scrub prepared steps.
Tensor certificates use the existing core checker; native actions are replayed
and labeled separately. The browser displays exported check records, while
`viz.recheck_diagram` rechecks supported evidence in Python.

The ten-page gallery is `examples/graphics_algebra.py`. Exact source, binding and
slot identities, conditions, cameras and bounded replay survive offline exports
and composition. Missing strategy timings remain unavailable. The guide includes
ten sample images and supported-model limits.


## Scale, core scripts and release

The [Stages 9–10 guide](visualization-release.md) and
[release gallery](../examples/graphics_release.py) cover packed datasets,
semantic zoom, core Arb/compiled services, scoped interval enclosures, optional
WASM arithmetic, notebook MIME and publication bundles.
[graphics_script.ws](../examples/graphics_script.ws) generates plots directly
inside the core script runner, including native sliders and composition.
