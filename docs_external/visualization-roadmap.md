# WolfSymb graphics: ten implementation stages

The existing curve renderer is the starting point. Every stage must retain
standalone offline HTML, explicit numerical trust, native expression provenance,
LaTeX labels, portable specifications and regression coverage.

All ten stages are complete. This page records the stage contracts and acceptance evidence; for usage start
from the [graphics guide](visualization.md) and the [plotting reference](reference/guide-visualization.md).

| Stage | Deliverable | Completion gate | Status |
|---|---|---|---|
| 1 | Immutable 2D scene model and primitives: points, lines, arrows, polygons, rectangles, circles/ellipses/disks, typed Bézier paths, LaTeX/plain text, embedded raster images; styles, groups, affine transforms, clipping, coordinate frames, primitive inspection and compact interactive camera/range controls. | All primitives render from Python and JSON in offline HTML and SVG; curve annotations work; export parity, validation and browser tests pass. | Complete |
| 2 | Composition: overlay independent figures, grids, insets, shared axes, shared controls, legends and colorbars. | Mixed-panel document exports and reopens with explicit binding/identity conflict handling. | Complete |
| 3 | Comprehensive 2D plotting: analytic/data/parametric/polar curves, discrete/statistical plots, density/heatmap/contour/implicit/region plots, vector/stream fields, complex plots and specialized 2D coordinates. See the Stage 3 coverage contract. | Every listed family has a working API, offline interactive reference gallery, numerical checks and paper export; no placeholders counted as implemented. | Complete; numerical/specialist limits documented |
| 4 | Rich local interaction: selectors, locators, probes, linked selection, animation, undo, worker evaluation, cancellation and cache. | Responsive controls and zero stale result overwrite under stress; replayable state. | Complete |
| 5 | Core 3D: surfaces, parametric curves/surfaces, meshes and geometric primitives; orthographic/perspective camera, picking and math labels. | Offline interactive gallery with explicit vector/raster export reporting and context-loss recovery. | Complete |
| 6 | Advanced 3D: clipping planes, slices, vector fields, approximate implicit surfaces and supported volume rendering. | Geometry and interaction fixtures; no unsupported topology guarantees. | Complete |
| 7 | Advanced complex analysis: interactive cut/path laboratory, zero/pole analysis, explicit sheet state and supported analytic-continuation adapters. Basic complex-plane/domain-coloring and Re/Im/Abs/Arg plots belong to Stage 3. | Log/sqrt and research-function examples with branch conventions and trust metadata. | Complete; numerical limits documented |
| 8 | Algebra/proof graphics: typed tensor ports, expression DAGs, rewrite diffs, proof histories and strategy timelines. | Stable source links, binder/slot preservation and checker-backed certificate display. | Complete; supported native models and integration limits documented |
| 9 | Scale and numerical services: binary geometry/tiles, aggregation, semantic zoom, optional WASM/numeric backends and scoped interval enclosures using existing jobs. | Bounded memory/cancellation; independent enclosure checks; no invented point identity in aggregates. | Complete; supported interfaces and limits documented |
| 10 | Host integration and release: native Wolfbook/Jupyter adapters, cross-browser/accessibility review, publication layout, reproducible export manifests and documentation. | Same spec works across supported hosts; offline and publication acceptance gallery passes. | Complete; supported interfaces and limits documented |

## Stage 1 contract

Stage 1 is the reusable 2D drawing foundation. It adds `graphics`, `Primitive`,
`Style`, `Transform`, primitive constructors and `Figure.with_primitives`.
It does not implement independent-figure overlay, subplot layout, 3D, live
geometric constraints or mathematical claims about user-supplied geometry.

The portable schema advances to `wolfsymb.visual/2` for scenes, while existing
v1 curve figures remain readable. Primitive identities survive serialization and
camera changes. Numeric geometry is bounded and declarative; paths are typed
commands, images are embedded PNG/JPEG/WebP, and no SVG/HTML/code is accepted as
primitive content. Data, normalized panel, and viewport-pixel coordinates are
explicit. Descendants of a group inherit its coordinate frame; mixed coordinate
frames belong in separate top-level groups. Matrix composition applies the
rightmost transform first. Clip rectangles use local coordinates and transform
with their containing node.

## Stage 1 acceptance record

Implemented in `python/wolfsymb/viz/scene.py` and `graphics/src/scene*.ts`, with
shared browser/Node SVG output. The gallery covers all twelve node families,
curve annotations, nested transforms, clipping, explicit frames and raster
reporting. Python integration, runtime geometry and Chromium screenshot tests
cover these contracts, including compact range editing, aspect lock, invalid
range rejection and offline snapshot reopening.

The six
visual demonstration cards are geometric groups in one coordinate system, not
a Stage 2 subplot implementation.

## Stage 2 acceptance record

Implemented `overlay`, `grid`, `inset`, `colorbar` and `ColorBar`, with immutable
v3 document specifications, nested layout flattening and panel-qualified
identities. Overlay preserves source expressions and records coordinate/input
remapping. Matching parameter/context identities share controls; incompatible
control signatures fail explicitly, with an independent-controls option.
Shared x/y groups propagate camera edits, wheel zoom, pan and keyboard changes.
One compact toolbar selects the active panel. Insets keep independent cameras,
and their bounds participate in annotation collision avoidance.

Shared/panel vector legends, scalar colorbar declarations, color consistency,
actual-view snapshots, SVG ID scoping, raster manifests and offline HTML/JSON
reopening are covered by Python, runtime and browser tests. The reference gallery
is `examples/graphics_composition.py`. Stage 3 is recorded below; Stages 9–10 are recorded below.

## Stage 3 coverage contract

The full plot-family inventory and acceptance criteria are in
[visualization-stage3.md](visualization-stage3.md). Density plots, line/filled
contours, region plots, complex-plane plots and domain coloring are explicit
Stage 3 requirements. They must not be deferred wholesale to Stage 7.
The inventory covers scientific, statistical and general data-oriented 2D
families, with an extension mechanism for specialized views. "All possible"
means broad family coverage and extensibility, rather than claiming a finite
catalogue can enumerate every future visualization.

Core dependencies are tracked separately in
[upstream-graphics-stage3-tasks.md](upstream-graphics-stage3-tasks.md).
That file is the handoff to the agent working on the core. It distinguishes
confirmed missing APIs, existing features requiring integration, and optional
later numerical services. Core work must not become a dependency for offline
plot families that can already run with the existing elementary evaluator or
explicit numerical data.

## Stage 3 acceptance record

Scientific v4 leaves now support the comprehensive 2D family inventory and
compose with existing v1/v2 leaves in v3 documents. Native core projections,
predicates, lazy piecewise, scalar helpers and per-function catalogue metadata
are integrated with the offline evaluator. The reference gallery has eight
pages / 58 panels plus standalone interaction examples. The guide and nine
sample images are maintained in docs_external.

Validation passed 195 Python tests, 44 runtime tests and 20 browser tests,
plus type checking, installed-wheel smoke checks, deterministic exports and
visual PDF/PNG review. Algorithms, trust, raster content and specialist limits
are documented in visualization-2d.md. Stage 4 is recorded below. Stage 5 is recorded below.

## Stage 4 acceptance record

Implemented bounded numeric selectors, parameter-bound 2D locators, pinned
analytic probes, supplied-series row selection and explicit cross-panel linking,
local parameter playback/scrubbing, undo/redo and portable replay. Shared controls
and cameras update together; document undo restores the whole linked state.
The additional controls occupy one compact Interact menu. LaTeX labels continue
to use the bundled SVG typesetter.

Interactive leaf renders run in offline Blob workers. Superseded running work
is terminated; request IDs and view revisions fence every response. Per-panel
LRU caches have entry and byte budgets. Export freezes the current state and
retains marks, values and a validated bounded journal. Tests cover worker stress,
cache reuse, sandboxed notebook execution, selection identity and reopening.
The runnable gallery is examples/graphics_interaction.py. The guide, sample
images, exact limits and verification record live in visualization-interaction.md
and visualization-stage4-acceptance.json. Initial document shared-y fitting and
static export retain the synchronous common renderer. Core 3D is recorded below.

## Stage 5 acceptance record

Implemented immutable v5 3D leaves for native-expression surfaces, parametric
surfaces and curves, supplied meshes and point clouds, and 3D geometric
primitives. Bundled Three.js provides WebGL2 rendering, orbit/pan/zoom controls,
perspective and orthographic cameras, ray picking and geometric tessellation.
Math labels remain offline vector glyphs. V3 documents combine 2D/3D panels
with shared native controls, undo/replay and one compact toolbar.

The nine-page reference gallery is examples/graphics_3d.py. Projected-vector SVG
and GPU raster SVG report their actual representations and precision. Context
loss falls back to vectors; a real loss/restore test preserves camera and
parameters. Four-context view-local pooling, offscreen release, worker
cancellation, stale-result fencing, installed-wheel rendering and narrow-view
controls are covered. The guide and eleven sample images are maintained in
visualization-3d.md; the machine-readable record is
visualization-stage5-acceptance.json.

Validation passed 195 Python tests, 56 runtime tests and 39 Chromium browser
tests, plus type checking, installed-wheel API/browser checks and visual PDF/PNG
review. Sampling is float64, normalized render buffers are float32, and
projected SVG uses painter sorting with documented intersection/transparency
limits. Advanced clipping planes, fields, slices, implicit surfaces and volumes
remain Stage 6.

Stage 5 follow-up adds configurable colored ambient/directional/point lights,
a folded Lighting menu with color/intensity controls, and portable lighting state.
Camera motion defers collision routing until idle; the local reference fixture
improved from 146.7 ms to 16.7 ms median frame time. Screen-space triangle-strip
curves retain their width and use a small depth bias against coincident surfaces.
The measurement record is visualization-stage5-motion.json.

## Stage 6 acceptance record

Implemented world-coordinate clipping planes and sampled mesh sections, native
and supplied-grid scalar slices/isosurfaces, normalized vector arrows with
magnitude colors, forward fixed-RK4 streamlines, and native/supplied WebGL2
MIP/threshold volumes. Typed controls, worker cancellation, native provenance,
color scales, clipping and level state survive undo and offline reopening.

Three.js provides the GPU volume ray marcher. The bounded scalar textures use
8-bit channels; projected-vector exports visibly substitute orthogonal slice
previews. Browser raster SVG/PNG retains the GPU representation, including in
composed documents. Mesh clipping and sections are shared by display, picking
and SVG, with no capping/topology guarantee. All scalar/geometry budgets and
algorithmic limits are documented in visualization-advanced3d.md.

The 13-page gallery is examples/graphics_advanced3d.py. Analytical, browser,
installed-wheel, context-loss and publication checks are recorded in
visualization-stage6-acceptance.json. Stage 7 is recorded below.


## Stage 7 acceptance record

Implemented a versioned complex_analysis extension on v4 leaves: immutable native
log/power DAGs, branch-node identities and LaTeX formulas, independent starting
sheets, a selected cut convention, editable continuation paths, linked value and
history views, and sampled zero/pole net-order candidates. Known singularities,
phase/pole clearance and work limits stop the displayed path at the last valid
sample. One Path scrubber and a View foldout retain the compact interface, with
precise point editing, Fit path, keyboard handles, narrow-screen scrolling,
undo/replay and worker cancellation.

The HPL/GPL adapters use the existing core G_batch ball evaluator to seed suffix
values at a fixed base. The offline browser integrates their differential system
with adaptive step-doubled RK4. Native source/branch identities, core seed
conventions, float64 rounding, current suffix values and numerical trust metadata
survive inspection and export. Independent laboratories compose in grids; SVG
retains vector mathematics/paths and explicitly reports its domain-coloring PNG.

The twelve-page reference gallery is examples/graphics_complex.py. The guide and
fourteen sample images live in visualization-complex.md. Analytical, core-endpoint,
offline browser, worker stress, saved-state, composition and mobile checks are
recorded in visualization-stage7-acceptance.json. Scans and continuation remain
numerical estimates; unsupported inverse/nonholomorphic adapters fail explicitly.
The optional 3D Riemann sheet view adds connected affine log/power meshes,
bounded multi-cut patches and explicitly local quadratic GPL/HPL ribbons.
The lifted path and current marker share the continued values and are occluded
by nearer sheets; component/turn
controls, colored lights, persistent orbit camera, shared context pool,
projected fallback and GPU raster exports retain the compact interface.

Stage 8, recorded below, adds algebra/proof graphics, typed tensor ports, expression DAGs,
rewrite diffs, proof histories and strategy timelines.


## Stage 8 acceptance record

Implemented the optional version-1 algebra extension on v2 leaves: native
expression DAGs, stable source hashes/argument paths, subtree collapse and source
inspection, typed tensor ports and term-local contractions, free legs and typed
zeros, signed prepared slot permutations, canonical views, structural rewrite
comparisons, proof histories and strategy timelines. Original source payloads
retain native assumptions/contexts, exact numbers, tensor declarations, slot and
binder identities, derivatives and curvature conventions.

Existing tensor certificates run through check_certificate. Native action
records are replayed using apply_action and explicitly distinguished from an
independent certificate check. Exported witnesses can be rechecked in Python;
the offline browser displays the recorded check and never invents a proof or
missing elapsed timing. Strategy views reuse simplify(report=True), including
cost changes and nonzero-domain conditions.

Selection, collapse, cameras, steps, timeline mode and bounded replay survive
standalone and composed exports. The ten-page reference gallery is
examples/graphics_algebra.py; ten actual browser images and source manifests
accompany visualization-algebra.md. Tests include same-name tensor declarations,
typed zeros, nested dimension witnesses, derivative ancestry, rejected and
tampered evidence, source round trips, keyboard navigation, offline reopening
and narrow screens. See visualization-stage8-acceptance.json.

A core-owned tensor transport, complete noncommutative-algebra/trace transport,
per-step timing and explicit custom-head binder semantics are follow-ups listed
in upstream-graphics-stage8-tasks.md. Existing native Expr/TensorExpr viewers
work without them. Stages 9–10 are recorded below.


## Stage 9 acceptance record

Implemented checksummed little-endian binary XY/grid sources, bounded decoded
caches, extrema-preserving line overviews, counted scatter bins, viewport grid
means and semantic refinement into original rows/cells. Aggregates never acquire
individual observation identities. Workers reuse immutable source data while
retaining cancellation and stale-response fencing.

Core evaluate_batch, compiled C evaluation and evaluate_box now prepare portable
records, retaining per-point/box status, precision, native source, certification
scope and cancellation. Saved enclosures can be rechecked in Python. Optional
locally generated WASM handles bounded unguarded real arithmetic, with actual
backend reporting and interpreter fallback for other programs or blocked WASM.

Binary sources are finite XY or regular scalar grids; packed 3D meshes and remote
tile services are outside this adapter. Core services act on fixed source points
or boxes, without browser kernel callbacks. The complete limits, nine sample
images and verification records accompany visualization-release.md.

## Stage 10 acceptance record

Core .ws scripts directly generate curves, surfaces, density/contour/parametric
plots, supplied data, numeric samples/enclosures, algebra diagrams, native sliders
and composed documents. savePlot/publishPlot and --figures produce portable
outputs; --md embeds actual vector previews. Python exposes the same direct
plot constructors.

Added standard notebook MIME with opaque sandboxed HTML, declarative source and
optional vector fallback. The shipped WolfViz.wl adapter verifies bundles,
displays SVG previews and opens the interactive web view; its core-script bridge
was exercised in a new Wolfbook notebook. It does not replace the host's output
renderer. Publication bundles retain hashes, source, renderer identity and
physical sizing; the browser exports manifests for the actual saved view.

Chromium, Firefox and WebKit release tests cover offline operation, notebook
frames, numeric/backend scope, semantic zoom, keyboard/narrow layouts, 3D camera
controls, export hashes and composition. Status live regions and reduced-motion
styles add no toolbar clutter. Accessibility review is bounded testing, not
formal certification. See visualization-stage9-10-acceptance.json and the
release guide for reproducibility and host boundaries.
