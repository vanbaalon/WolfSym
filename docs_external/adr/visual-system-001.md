# ADR VIS-001: portable, browser-first graphics foundation

Date: 2026-10-24. Status: implemented first slice; the full Visual System plan remains a roadmap.

## Repository audit

The Python API exposes native immutable `Expr` values, `kind`, `args`, `head`,
`head.is_builtin`, symbol assumptions, `Expr.context`, `Context.id`, characteristic,
conventions, `api.digest`, `api.to_text(..., 'core')` and `api.latex`.
These are the source of truth. No expression display string is parsed as code.
`api.digest` plus context identity and symbol assumptions travel with every curve.

`codegen.py` provides shared-DAG C/CUDA batch compilation, requiring a native
compiler and shared library. It is useful for future heavy sampling, but cannot
run in a disconnected browser. `api.evaluate` provides Arb numerics; its ball
certification does not extend to a browser's float64 samples.

Contexts expose arbitrary conventions but there is no retained analytic-domain
record attached to a result after cancellation. The expression
`(x*x-1)/(x-1)` retains a reciprocal guard until explicitly cancelled. After
`cancel`, a client must pass `exclusions=[1]`. Visuals cannot reconstruct erased
history. No kernel semantics were changed.

The inspected Wolfbook extension registers `x-application/wolfram-language-html`
with `out/client/index-with-messaging.js`. There is no existing WolfSymb
VisualSpec renderer registration in this repository. This slice provides a
sandboxed `_repr_html_` for hosts that allow HTML frames and script execution,
and standalone HTML; it does **not** claim a native Wolfbook MIME adapter.
A browser test verifies the frame independently of a notebook kernel. No
notebook file or extension source was modified.

## Decisions

* `wolfsymb.viz.plot` / `explore` compile native DAGs to bounded allowlisted
  instructions and a versioned `wolfsymb.visual/1` JSON value.
* A flat topologically ordered program preserves sharing. Numeric inputs bind
  to native symbol digests, including assumptions/context, rather than names.
* The TypeScript evaluator uses no `eval`, `Function`, imports from figure
  content, or Python/Wolfram callbacks. It supports real elementary functions;
  unsupported user heads and undeclared parameters fail at construction.
* Browser sliders, pan, zoom, inspection, legend visibility and preview/refinement
  run locally with no server or kernel. Refinement is bounded and synchronous,
  scheduled with a revision gate; no worker or kernel job protocol is claimed.
* SVG is canonical for this first 2D slice. The same sampler/render function
  drives browser and Node export. MathJax TeX SVG paths are embedded, including
  glyphs, so math remains vector and offline without installed TeX or fonts.
* MathJax 3.2.2 is pinned for its known synchronous SVG API, restricted to `base`
  and `ams`. No `html`, `require`, autoload or link packages are enabled. The
  legacy dependency is isolated behind `math.ts`; migration to v4 is a separate
  compatibility decision. Its Apache license and third-party notices are distributed.
* Canonical immutable JSON is the Python figure value; mutable browser camera,
  parameters, visibility and selection live in separate view state.
* Specs are bounded to 1 MB, 8 layers, 17 inputs, 512 instructions per layer,
  64 instruction depth, 64 guards, 128 supplied exclusions, and 4096 characters
  per label. Per-curve adaptive evaluation is capped at 8192 (1800 for preview).
* Affine guard roots move with parameter values. Other guard sign changes are
  located numerically. Both are drawing aids, not certificates. Missing analytic
  restrictions, multiple roots and aliased oscillations can remain unresolved.
* No curve is connected across a declared exclusion or a located reciprocal
  root. Curvature/nonfinite regions that exhaust refinement are left as gaps.
  Nonfinite values and values exceeding `|y|=1e100` are omitted and reported.
* Trust is always `sampled`, precision is 53-bit float64. No enclosure, exact root,
  global domain completeness or identity proof is implied by a plot or marker.
* Exported SVG includes source, context, parameter/camera, precision, renderer,
  font strategy, warning and rasterization metadata. Math is paths; tick labels
  remain SVG text. Browser PNG is explicitly raster; optional PDF/PNG conversion
  uses CairoSVG. Python SVG/diagnostics require Node; HTML/browser export do not.

## Scope and follow-up

Implemented: initial VIS-001–003, the elementary evaluator/control portions of
VIS-004–006, SVG/offline HTML plus optional PDF/PNG parts of VIS-007, and tests/demo.
No binary tile protocol, CBOR visual schema, kernel jobs, rigorous enclosures,
implicit plots, complex plots, 3D, tensor/proof graphs, linked views, custom
Wolfbook MIME renderer, Jupyter comms, or performance SLO is claimed.

Next: real Wolfbook adapter with an agreed MIME/CSP contract, schema migration
policy and tile protocol, viewport/error-aware sampler, worker cancellation and
measured latency budgets; then complex analysis and tensor/proof views. Reuse
existing kernel jobs when introducing kernel-backed computation. Keep the
standalone browser path functional throughout.

## Verification

`tests/unit/test_viz.py` exercises real WolfSymb expressions and the exported
runtime together, including moving pole guards, analytic holes, cancellation,
context/symbol identity, JSON round trips and unsupported functions.
`graphics/tests/engine.test.ts` tests geometry and hostile specs independently.
`graphics/tests/browser.spec.ts` checks disconnected Chromium controls, script
isolation, sandboxed notebook HTML, SVG download, and parameter revision behavior.
`graphics/benchmark.mjs` reports named runtime/version, sampling time and counts;
these measurements are evidence, not universal release guarantees.

## Stage 1 extension (2026-10-24)

The implementation now includes VisualSpec v2 scene nodes, while preserving the
v1 reader. Python constructors and shared TypeScript projection support points,
polylines, arrows, polygons, rectangles, exact affine ellipses/circles/disks,
typed Bézier paths, vector math/escaped text, embedded raster images, styles,
groups, local clip rectangles and explicit coordinate frames. `with_primitives`
adds scene annotations to existing curve figures. Pure geometry has the distinct
`user_geometry` label. Export manifests retain embedded raster IDs in PDF rather
than reporting the whole scene as vector.

The compact browser toolbar provides zoom buttons, reset, and two menus. View
contains editable axis bounds and aspect lock; Export contains formats. Existing
wheel, pointer and keyboard navigation remains local. Camera bounds and aspect
are persisted by snapshots. No independent-figure composition or 3D is included.
See `visualization-roadmap.md` for the ten-stage plan and Stage 1 acceptance gate.
