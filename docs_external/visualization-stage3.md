# Stage 3: comprehensive 2D plotting contract

Status: complete, with the documented numerical and specialist limits. Updated 24 October 2026.

This page is the acceptance record of Stage 3. Stages 4–10 have since been completed (see the
[roadmap](visualization-roadmap.md)); sentences below about work that "remains" for a later stage describe
the state when Stage 3 closed. For current usage read the [scientific 2D guide](visualization-2d.md) and the
[plotting reference](reference/guide-visualization.md).

This expands Stage 3 of the ten-stage graphics roadmap. Stages 1 and 2 provide
the scene foundation, annotations and composition. Stage 3 adds the following
plot families. Similar views should share a small set of typed layers and
sampling algorithms, rather than duplicating a renderer for every public name.
The implemented APIs, sample images, mathematical definitions and limits are documented in [visualization-2d.md](visualization-2d.md). The inventory below is retained as the original acceptance contract.

## Required plot-family inventory

| Family | Required variants | Entry points / checks |
|---|---|---|
| Analytic Cartesian curves | Multiple functions; real component views; filled curves; between-curve fills; stacked curves; domain exclusions | `plot`, `fill_between`; constants, poles, oscillatory functions and disconnected domains |
| Parametric curves | One/multiple curves, closed curves, self-intersections, orientation arrows and scalar coloring along a path | `parametric`; circle, Lissajous figure and cusp; preserve parameter coordinates in inspection |
| Polar curves | Analytic and sampled polar data; negative-radius convention; explicit angular units and wrapping | `polar`, `list_polar`; rose, spiral and radial discontinuity |
| Discrete and sampled series | Lines, scatter, markers, steps, stems, lollipops, stairs and area; grouped/stacked series; irregular x coordinates and missing values | `list_plot`, `list_line`, `step`, `stem`, `area`; preserve observation IDs and gaps |
| Uncertainty | Symmetric/asymmetric x/y error bars, confidence/error bands, ribbons and covariance ellipses | `errorbar`, `band`; distinguish supplied uncertainty from numerical sampling error |
| Scalar density / heatmaps | Analytic `f(x,y)` density, regular/irregular grid data, masked cells, discrete categories, raster/array images, matrix plots and sparsity patterns | `density`, `heatmap`, `matrix_plot`, `sparsity`; constant field, saddle, missing cells and pixel/grid extents |
| Contours | Explicit/automatic levels, isolines, labeled contours, filled contours, density-plus-contour overlays; regular grid and scattered-data variants | `contour`, `contourf`, `list_contour`; nested circles, saddle ambiguities, plateaus and holes |
| Implicit curves | `f(x,y)=c`, several level sets, disconnected components, tangencies, cusps and singular intersections | `implicit`; circle, lemniscate, cusp, crossing lines and near-tangent components; unresolved cells remain visible |
| Regions and inequalities | Boolean combinations of inequalities/equalities, open/closed boundaries, hatching and masks | `region`; annulus, half-plane intersections and strict-boundary cases; separate fill geometry from boundary semantics |
| Irregular meshes and fields | Triangulated scalar fields, colored triangular cells, contours over meshes, explicit polygons and supplied connectivity | `triangulation`, `tripcolor`, `tricontour`; no interpolation across declared mesh holes |
| Vector fields | Analytic/sampled arrows, direction/length/color scaling, normalized arrows, masks and legends | `vector`; rotation, saddle, zero field and singular vector field |
| Flow / stream fields | Streamlines, stream arrows, seed control, scalar-colored flow, density-plus-stream overlay and line-integral-convolution view | `stream`, `stream_density`, `lic`; bounded integration, masks, stagnation and closed orbits; streamlines are sampled trajectories |
| ODE trajectories / phase portraits | Supplied or locally integrated planar trajectories, direction field overlays and initial-condition markers | `phase_portrait`; oscillator, saddle and a damped system; record integrator, tolerance and termination status |
| Complex-plane geometry | Complex point/line/scatter data, complex parametric paths, mapped paths and mapped coordinate grids | `complex_list`, `complex_parametric`, `complex_grid`; identity, `z**2` and a rational map |
| Complex component views | Re/Im versus a real parameter; modulus/argument versus a parameter; Re, Im, modulus, log-modulus and argument over a complex-plane domain | `re_im`, `abs_arg`, component selection on scalar plots; preserve phase wrapping and undefined argument at zero |
| Complex domain coloring | Phase hue, modulus shading, phase/modulus contours, complex-valued sampled grids, invalid-value masks and explicit branch conventions | `complex_plot`, `complex_density`, `complex_contour`; `z`, `1/z`, `exp(z)`, `log(z)` and `sqrt(z)`; finite samples do not certify zeros/poles or sheet continuation |
| Univariate distributions | Histograms with explicit binning/weights/normalization; empirical CDF, survival, density/KDE, rug, box, violin and quantile views | `histogram`, `ecdf`, `kde`, `box`, `violin`; empty/constant samples, weighted bins and normalization checks |
| Bivariate distributions | 2D histograms, density histograms, hexagonal bins, joint/marginal density views, KDE contours, scatter-density and correlation matrices | `histogram2d`, `hexbin`, `density_histogram`, `joint_plot`; count/mass conservation; define boundary-bin ownership |
| Distribution comparisons | QQ, PP, probability/quantile plots and residual views | `qq`, `pp`, `residual`; supplied reference distributions or a supported explicit model; show estimated/model parameters |
| Categorical and summary charts | Grouped/stacked/normalized bars, horizontal bars, dot/bubble charts, pie/donut, mosaic and Marimekko-style views | `bar`, `bubble`, `pie`, `mosaic`; exact category ordering, totals and area/size conventions |
| Time / event data | Time/date axes, irregular time series, intervals/events, timelines/Gantt, OHLC/candlestick and calendar heatmaps | `time_series`, `timeline`, `ohlc`; explicit timezone/calendar handling and stable observation identity; no implicit financial interpretation |
| Specialized coordinates | Cartesian, log/semilog/log-log/symlog, polar, ternary/simplex, radar, parallel coordinates and Smith-chart transforms | Typed coordinate/scale transforms; inverse-transform hover, clipping and valid-domain checks |
| Ordinary graph and relation views | Data graphs, adjacency/relationship matrices, trees/dendrograms, Sankey/alluvial and chord diagrams | Typed nodes/edges/weights with stable IDs and declared layout algorithms; algebraic tensor/proof semantics remain Stage 8 |
| Spatial data in a 2D panel | Supplied planar geometry and geographic coordinates, point/line/polygon layers, choropleths and explicit projections | `spatial`, `choropleth`; offline supplied geometry/projection support; no required map-tile server or geocoding service |
| Extensible 2D layers | Custom vector geometry and explicit raster fields with source/data links, transforms, masks and inspection | Reuse existing primitives plus a documented typed layer extension contract; never accept executable callbacks or arbitrary HTML/SVG from untrusted specs |

Specialized statistical, calendar, graph and projection algorithms may use
focused, audited numerical libraries. Dependencies must be bundled or optional
with an explicit capability check. A placeholder renderer or an unavailable
adapter does not satisfy a required inventory row.

## Shared functionality required across families

- Native symbolic expressions and explicit numerical datasets are both valid
  inputs. Multiple spatial variables and multiple output components must be
  compiled together; preserve shared subexpressions and parameter identities.
- Support overlays, grids, insets, shared axes and controls from Stage 2, without
  adding a toolbar per plot. New color-valued layers must consume the same
  typed color mapping as their colorbar; colorbars cannot be decorative guesses.
- Keep wheel/pinch zoom, pan, direct range edits, Fit and reset meaningful for
  each coordinate system. Resample analytic views when their sampled domain
  changes. Explicit datasets retain their original coordinates and identities.
- Use correct linear/log/symlog/polar scales, configurable ticks, math labels,
  aspect rules, units and color normalization, including symmetric/diverging,
  cyclic phase, categorical and logarithmic mappings. Core unit semantics need
  a separate explicit contract; display labels alone must not claim dimensional
  checking or conversion.
- Treat missing/nonfinite values, masked regions, periodic seams, branch cuts,
  singularities and invalid logarithmic domains as explicit geometry gaps or
  masks. Do not interpolate across them silently.
- Keep annotation label/arrow collision avoidance, including inset occlusion.
  Inspection must expose the relevant x/y/t/z coordinates, scalar/vector/complex
  values, data IDs, source, evaluation method and uncertainty/trust level.
- Preserve offline HTML, JSON snapshots and SVG/PDF/PNG export. Dense scalar
  fields and LIC images may be raster layers; declare that in the manifest and
  keep axes, guides, paths and math labels vector where supported. Do not
  promise a fully vector domain-coloring image when the implementation uses tiles.
- Use bounded sample counts, resolution, integration steps and memory. Expose
  unresolved cells/intervals and sampling settings. Phase colors and visually
  closed contours do not constitute topology or root-isolation certificates.

## Complex analysis boundary between Stages 3 and 7

Stage 3 includes useful complex plots now: complex data, mapped paths/grids,
Re/Im/Abs/Arg views, domain coloring and complex-plane scalar contours. It must
store the actual evaluator branch convention, distinguish undefined phase from
zero, and display supplied/known cuts without drawing across them.

Stage 7 adds the advanced laboratory: path continuation, sheet switching,
branch tracking, cut crossing analysis and supported HPL/MPL/QSC continuation
adapters. A principal-branch plot does not imply those features are implemented.
Existing complex core evaluation should be reused; missing browser lowering is
a graphics task, rather than evidence that the core lacks complex numbers.

## Implementation order within Stage 3

These are work packages inside the existing stage, not extra roadmap stages:

1. Typed multi-input/multi-output real and complex programs; datasets, masks,
   scale transforms, scalar/color mapping and common diagnostics.
2. Parametric/polar/discrete/data/uncertainty views.
3. Density, grid/mesh heatmaps, line/filled contours, implicit curves and regions.
4. Vector/stream fields, local ODE trajectories and phase portraits.
5. Complex data/component/domain-coloring views and their contour overlays.
6. Distribution, summary and categorical views.
7. Time/event, specialized coordinate, graph/flow and offline spatial views.
8. Coverage audit, compositional integration, browser/export parity and gallery.

No inventory family may disappear during implementation. If a family is split
into a later delivery, record the exact variants, reason and replacement stage;
the Stage 3 completion status must remain accurate.

## Acceptance gate

Each required family needs: a working documented API; analytic and/or supplied
data fixtures as appropriate; meaningful numeric or geometric checks; offline
interactive gallery coverage; composition and camera/range tests; deterministic
snapshots; and SVG/PDF/PNG checks with honest raster reporting. A static screenshot
alone is not sufficient.

Core-agent dependencies and acceptance tests are tracked in
[upstream-graphics-stage3-tasks.md](upstream-graphics-stage3-tasks.md). Optional
host numerical services must not make ordinary Stage 3 interaction depend on a
live kernel.

## Implementation and evidence

All 25 inventory families now have concrete constructors or reusable typed
scene/data layers. No row is satisfied by an unavailable optional adapter.
The reference generator creates eight offline pages / 58 panels plus a
standalone density-contour control example. Statistical definitions, prepared
values, bin boundaries, source identities, transforms, principal branches,
raster layers and numerical limits travel with the specification/export.

Implementation: `python/wolfsymb/viz/{program,scientific,statistics,views}.py`,
`graphics/src/{numeric,scales,png,scientific-model,scientific}.ts`, and the shared
renderer/browser/document modules. Formal v4 leaf and extended v3 document
schemas ship in `graphics/`. Existing v1/v2 remain readable.

Tests cover browser/native-Arb complex values on both sides of cuts, undefined
phase, lazy masks, contour residuals, ribbon geometry, nonuniform grid/mask
ownership, PNG decoding, scalar-colorbar agreement, oscillator energy, scale
round trips, histogram mass/density, covariance, triangulation area, topology
and flow validation, projection inverses, source/identity preservation, hostile
payloads, offline controls/pinch and HTML/JSON/SVG/PNG reopening.

Specialist limits are explicit in the guide: finite sampling does not certify
implicit-curve completeness, isolated equality points or topology; local ODE
integration is approximate; basic statistical models do not silently fit
parameters; Sankey requires a balanced DAG and chord uses symmetric relations;
spatial views consume supplied geometry with explicit seam/projection limits.
Unsupported symbolic heads fail lowering and remain separate upstream/Stage 7
work. Worker execution/cancellation and linked selection remain Stage 4;
3D starts at Stage 5.

## Final acceptance record — 24 October 2026

- 195 Python integration/core/example tests passed.
- 44 TypeScript numerical/geometry/runtime tests passed; type checking passed.
- 20 Chromium browser tests passed, including offline resampling, all reference
  pages, native lazy piecewise, log ranges, pinch and snapshot/export reopening.
- A built wheel installed into a clean environment passed native helpers,
  predicates, piecewise, catalogue and standalone SVG/HTML/JSON checks.
- The publication PDF was rendered with Poppler and visually reviewed.
- Eight reference pages contain 58 panels; standalone interactive density/
  contour and native piecewise/helper examples are included. Nine PNG samples
  and export manifests are maintained in docs_external/images/visualization-stage3.

The implemented core projections, predicates, Boolean/piecewise expressions,
real scalar helpers and catalogue are integrated. The handoff register now
distinguishes completed core contracts from browser lowering and remaining
optional native service contracts.
