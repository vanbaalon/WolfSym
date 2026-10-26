# Plotting: scripts and wolfsymb.viz

Offline 2D and 3D figures built from native WolfSymb expressions or supplied data: no plotting server, Wolfram
kernel, Python process or network is needed to view the result. A figure is an immutable value (`Figure`) with a
canonical JSON `VisualSpec`; `fig.save("f.html")` writes a self-contained interactive page (sliders, pan and
zoom, hover, export), `.json` the spec, `.svg` a vector image (needs Node), `.pdf` and `.png` the optional
CairoSVG export. Expressions are compiled to a small bounded program and evaluated in float64 in the browser;
`samplePlot` and `enclosurePlot` use the core (Arb) instead, and are the way to plot special functions and other heads
without a browser evaluator (`viz.function_support()` lists the coverage). Plots are sampled evidence, not proofs: see
`diagnostics()` for exclusions, unresolved intervals and warnings.

Plotting in scripts: `plot`, `plot3d`, `densityPlot`, `contourPlot`, `parametricPlot`, `samplePlot`,
`enclosurePlot` (a range as `{x, a, b}`, or the binder `plot[x : a .. b](f)`), `listPlot`, composition
(`gridPlot`, `overlayPlot`), diagrams (`expressionGraph`, `tensorNetwork`) and `savePlot` / `publishPlot`. Options
are distinct string rules, `"title" -> "sine"`. A figure is a value: it echoes as `Figure(schema, WxH, hash)`,
can be assigned and composed, and a script keeps at most 64 of them. `wolfsymb run --figures file.ws`
publishes every figure beside the script.

Plotting from Python: `wolfsymb.plot`, `explore`, `sample_plot`, `enclosure_plot` and the functions of
`wolfsymb.viz` (191 names: scientific 2D, statistics, complex analysis, 3D, composition, interaction,
diagrams, large data, hypergeometric visual analysis). Ranges are keyword arguments, `x=(-3, 3)`, or `variable=x, domain=(-3, 3)`; controls are
`parameters={a: viz.slider(0, 3, value=1)}`. Python `viz.<name>` pages here carry the executed examples.

Mathematica correspondence: names in the Mathematica plot families are listed as aliases on each page. The
differences that matter: the range is `x=(lo, hi)` in Python and `{x, lo, hi}` in scripts (also accepted:
`list(x, lo, hi)`); options are keyword arguments or string rules, not `Name -> value` symbols; a function
argument is always a native expression (no callbacks); a plot of a parameter family is `explore` or
`parameters=`, there is no `Manipulate` over arbitrary code.

## Scripts: 2D and 3D plots

- [`plot`](plot.md) — the curve y = f(x) over [a, b], as a figure.
- [`plot3d`](plot3d.md) — the surface z = f(x, y) over the rectangle.
- [`densityPlot`](densityPlot.md) — a color map of f(x, y) over the rectangle, with a colorbar.
- [`contourPlot`](contourPlot.md) — contour lines of f(x, y) over the rectangle (nine levels).
- [`parametricPlot`](parametricPlot.md) — the plane curve (fx(t), fy(t)).
- [`listPlot`](listPlot.md) — scatter plot of the points.

## Scripts: core numeric services

- [`samplePlot`](samplePlot.md) — sample f with the core evaluator (257 points, Arb) into an offline plot.
- [`enclosurePlot`](enclosurePlot.md) — certified real enclosures of f on 32 fixed boxes of [a, b].

## Scripts: controls, composition and export

- [`slider`](slider.md) — a bounded numeric control, starting at lower.
- [`gridPlot`](gridPlot.md) — a grid of figures, two columns by default.
- [`overlayPlot`](overlayPlot.md) — one figure with the curves of all in a single coordinate system.
- [`savePlot`](savePlot.md) — write the figure to a file; returns the path.
- [`publishPlot`](publishPlot.md) — write a publication bundle; returns the path of its manifest.

## Scripts: algebra diagrams

- [`expressionGraph`](expressionGraph.md) — the expression as a shared directed acyclic graph.
- [`tensorNetwork`](tensorNetwork.md) — the tensor expression as a typed port graph.

## Python: functions of one variable

- [`explore`](explore.md) — plot with bounded controls evaluated in the browser.
- [`sample_plot`](sample_plot.md) — sample f with the core evaluator into an offline plot.
- [`enclosure_plot`](enclosure_plot.md) — certified real enclosures on fixed boxes.
- [`viz.parametric`](viz.parametric.md) — the plane curve (fx(t), fy(t)).
- [`viz.polar`](viz.polar.md) — the curve r(t) in polar coordinates.
- [`viz.fill_between`](viz.fill_between.md) — the ribbon between two expressions.
- [`viz.stacked_curves`](viz.stacked_curves.md) — Cumulative analytic ribbons of several expressions, resampled from the retained programs.
- [`viz.recheck_enclosures`](viz.recheck_enclosures.md) — Re-evaluate the retained boxes of an `enclosure_plot` at a precision; returns statuses and containment.

## Python: fields, contours, regions

- [`viz.density`](viz.density.md) — a color map of f(x, y) with a colorbar.
- [`viz.contour`](viz.contour.md) — contour lines of f(x, y).
- [`viz.contourf`](viz.contourf.md) — filled contours of f(x, y).
- [`viz.implicit`](viz.implicit.md) — the sampled curve f(x, y) = level.
- [`viz.region`](viz.region.md) — the region where a condition holds.
- [`viz.lt`](viz.lt.md) — The native predicate a < b, for `region`, masks and piecewise.
- [`viz.le`](viz.le.md) — The native predicate a <= b.
- [`viz.gt`](viz.gt.md) — The native predicate a > b.
- [`viz.ge`](viz.ge.md) — The native predicate a >= b.
- [`viz.eq`](viz.eq.md) — The native predicate a == b.
- [`viz.Condition`](viz.Condition.md) — A native predicate node (`op`, `args`) built by `lt`, `le`, `gt`, `ge`, `eq`; combine with `&`, `|`, `~`.

## Python: vector fields and flows

- [`viz.vector`](viz.vector.md) — arrows of the planar field (u, v).
- [`viz.stream`](viz.stream.md) — streamlines of the planar field (u, v).
- [`viz.stream_density`](viz.stream_density.md) — Stream-density view of a planar field: the speed raster with trajectories on top.
- [`viz.lic`](viz.lic.md) — Line integral convolution of a planar field (deterministic seeded noise, 24 steps).
- [`viz.phase_portrait`](viz.phase_portrait.md) — trajectories of the autonomous system x' = dx, y' = dy.
- [`viz.vector_data`](viz.vector_data.md) — Vector or stream view of a supplied field on a rectangular grid with explicit node coordinates (`mode=`).

## Python: supplied data series

- [`viz.list_plot`](viz.list_plot.md) — scatter plot of coordinate pairs.
- [`viz.list_line`](viz.list_line.md) — the points joined by a line.
- [`viz.step`](viz.step.md) — a step function: the previous y until the next x.
- [`viz.stem`](viz.stem.md) — vertical stems from a baseline to each point.
- [`viz.area`](viz.area.md) — the region between a line through the points and a baseline.
- [`viz.bubble`](viz.bubble.md) — Bubble chart: rows (x, y, size) with radius proportional to the square root of the size.
- [`viz.band`](viz.band.md) — a band through rows (x, lower, upper).
- [`viz.errorbar`](viz.errorbar.md) — points with symmetric or asymmetric error bars.
- [`viz.list_polar`](viz.list_polar.md) — Polar plot of supplied (angle, radius) data; `degrees=True` for degrees.
- [`viz.stacked_area`](viz.stacked_area.md) — Stacked areas of equal-length nonnegative series (`normalize=True` for column fractions).

## Python: grids, matrices and meshes

- [`viz.heatmap`](viz.heatmap.md) — a grid of colored cells.
- [`viz.matrix_plot`](viz.matrix_plot.md) — a matrix as colored cells, first row on top.
- [`viz.sparsity`](viz.sparsity.md) — Nonzero pattern of a matrix.
- [`viz.categorical_heatmap`](viz.categorical_heatmap.md) — Heatmap of category names with explicit order and palette.
- [`viz.list_contour`](viz.list_contour.md) — contour lines of a scalar grid, bilinear interpolation.
- [`viz.list_contourf`](viz.list_contourf.md) — Filled contours of a supplied scalar grid.
- [`viz.triangulation`](viz.triangulation.md) — Triangle-mesh view of (x, y, value) vertices; `mode=` is tripcolor, tricontour or tricontourf.
- [`viz.tripcolor`](viz.tripcolor.md) — Colors triangles of (x, y, value) vertices (supplied triangles or Delaunay, at most 500 points).
- [`viz.tricontour`](viz.tricontour.md) — Contour lines on a triangle mesh.
- [`viz.tricontourf`](viz.tricontourf.md) — Filled contours on a triangle mesh.

## Python: statistics

- [`viz.histogram`](viz.histogram.md) — a histogram of the sample.
- [`viz.ecdf`](viz.ecdf.md) — Empirical cumulative distribution: a right-continuous weighted step function.
- [`viz.survival`](viz.survival.md) — Empirical survival function, `ecdf(..., survival=True)`.
- [`viz.kde`](viz.kde.md) — a Gaussian kernel density estimate.
- [`viz.rug`](viz.rug.md) — Tick marks of the sample values along an axis.
- [`viz.box`](viz.box.md) — box-and-whisker plots of one or several samples.
- [`viz.violin`](viz.violin.md) — Violin plots: a Gaussian kernel density per group, with the kernel and bandwidth recorded.
- [`viz.quantile`](viz.quantile.md) — Quantile plot: sorted values against (i + 1/2)/n.
- [`viz.qq`](viz.qq.md) — Quantile-quantile plot against a reference sample or a standard normal model.
- [`viz.pp`](viz.pp.md) — Probability-probability plot against a reference sample or a standard normal model.
- [`viz.residual`](viz.residual.md) — Residual plot: observed minus predicted against predicted.
- [`viz.covariance_ellipse`](viz.covariance_ellipse.md) — The sample covariance ellipse of points at `sigma` standard deviations.
- [`viz.histogram2d`](viz.histogram2d.md) — Two-dimensional histogram of points; counts are checked to be conserved.
- [`viz.density_histogram`](viz.density_histogram.md) — Two-dimensional histogram normalized to a density.
- [`viz.hexbin`](viz.hexbin.md) — Hexagonal binning of points.
- [`viz.kde2d`](viz.kde2d.md) — Two-dimensional Gaussian kernel density estimate (`contours=True` for contour lines).
- [`viz.joint_plot`](viz.joint_plot.md) — A scatter plot with the two marginal histograms, as a grid document.
- [`viz.correlation`](viz.correlation.md) — Correlation matrix of equal-length columns; constant columns are masked.
- [`viz.bar`](viz.bar.md) — a bar chart.
- [`viz.pie`](viz.pie.md) — a pie chart (donut: inner radius fraction).
- [`viz.mosaic`](viz.mosaic.md) — Mosaic plot of a nonnegative contingency table (areas are proportional to the counts).

## Python: time, coordinates, relations, maps

- [`viz.time_series`](viz.time_series.md) — Values against Unix-second times; naive dates use an explicit timezone (UTC by default).
- [`viz.timeline`](viz.timeline.md) — Events (label, start, end[, lane]) as bars on a time axis.
- [`viz.ohlc`](viz.ohlc.md) — Open-high-low-close bars or candlesticks (1 to 128 rows (time, open, high, low, close)).
- [`viz.calendar_heatmap`](viz.calendar_heatmap.md) — A year of daily values on a Monday-first Gregorian calendar grid.
- [`viz.ternary`](viz.ternary.md) — Points in a ternary diagram (nonnegative triples normalized to sum 1).
- [`viz.radar`](viz.radar.md) — Radar chart of rows over axes with explicit ranges.
- [`viz.parallel`](viz.parallel.md) — Parallel-coordinates plot of rows over axes with explicit ranges.
- [`viz.smith`](viz.smith.md) — Smith chart of impedances, Gamma = (z/Z0 - 1)/(z/Z0 + 1) with an explicit positive reference.
- [`viz.graph`](viz.graph.md) — a node-link diagram.
- [`viz.tree`](viz.tree.md) — a rooted tree layout.
- [`viz.dendrogram`](viz.dendrogram.md) — Dendrogram of ascending linkage rows (a, b, distance, size).
- [`viz.sankey`](viz.sankey.md) — Sankey diagram of a weighted acyclic flow; internal nodes must conserve the supplied flow.
- [`viz.chord`](viz.chord.md) — Chord diagram of a symmetric nonnegative matrix.
- [`viz.project`](viz.project.md) — Project a point: `identity`, `equirectangular` (degrees) or `mercator` (Web Mercator metres; `inverse=True` reverses).
- [`viz.spatial`](viz.spatial.md) — Supplied GeoJSON (points, lines, polygons with holes) as a plane drawing; no tiles or geocoding.
- [`viz.choropleth`](viz.choropleth.md) — Spatial polygons colored by values keyed by feature id or by a property name.

## Python: complex analysis

- [`viz.complex_plot`](viz.complex_plot.md) — domain coloring of f(z) over the rectangle of the z-plane.
- [`viz.complex_density`](viz.complex_density.md) — A real component (`re`, `im`, `abs`, `logabs`, `arg`) of a complex function as a density plot.
- [`viz.complex_contour`](viz.complex_contour.md) — Contours of a component of a complex function.
- [`viz.complex_grid`](viz.complex_grid.md) — The image of the rectangular coordinate grid under a complex function.
- [`viz.complex_heatmap`](viz.complex_heatmap.md) — Domain coloring of a supplied grid of complex numbers.
- [`viz.complex_list`](viz.complex_list.md) — Supplied complex numbers as points in the plane (`joined=True` connects them).
- [`viz.complex_parametric`](viz.complex_parametric.md) — The image of a real parameter interval under a complex expression, as a plane curve.
- [`viz.re_im`](viz.re_im.md) — Re f(x) and Im f(x) of a complex expression of a real variable.
- [`viz.abs_arg`](viz.abs_arg.md) — |f(x)| and arg f(x) in two linked panels.
- [`viz.complex_lab`](viz.complex_lab.md) — An offline laboratory for branch cuts: draggable path, independent log/power sheets, linked value views.
- [`viz.gpl_continuation`](viz.gpl_continuation.md) — Seed G(a1, ..., an; z) and every suffix with the core ball evaluator for continuation along a path.
- [`viz.hpl_continuation`](viz.hpl_continuation.md) — The same for HPL a-notation letters (-1, 0, 1), using H(w) = (-1)^count(1) G(w).
- [`viz.ContinuationAdapter`](viz.ContinuationAdapter.md) — A bounded declarative differential system for complex continuation, never a Python callback.

## Python: 3D surfaces, curves and fields

- [`viz.surface`](viz.surface.md) — the surface z = f(x, y).
- [`viz.parametric3d`](viz.parametric3d.md) — the space curve.
- [`viz.parametric_surface`](viz.parametric_surface.md) — the surface (fx, fy, fz)(u, v).
- [`viz.implicit_plot3d`](viz.implicit_plot3d.md) — the surface f(x, y, z) = level.
- [`viz.slice_plot`](viz.slice_plot.md) — f(x, y, z) on a plane through the box.
- [`viz.volume_plot`](viz.volume_plot.md) — a ray-marched volume of f(x, y, z).
- [`viz.vector_plot3d`](viz.vector_plot3d.md) — arrows of a 3D field on a lattice.
- [`viz.stream_plot3d`](viz.stream_plot3d.md) — streamlines of a 3D field.
- [`viz.mesh`](viz.mesh.md) — an indexed triangle mesh.
- [`viz.list_plot3d`](viz.list_plot3d.md) — supplied 3D points with stable row identities.
- [`viz.list_volume_plot`](viz.list_volume_plot.md) — Volume rendering of a supplied uniform grid in [z][y][x] order (`None` marks missing samples).
- [`viz.list_isosurface`](viz.list_isosurface.md) — Isosurface of a supplied uniform scalar grid at `level`.
- [`viz.list_slice_plot`](viz.list_slice_plot.md) — Slice plane through a supplied uniform scalar grid.

## Python: scenes, primitives and transforms

- [`viz.graphics`](viz.graphics.md) — a 2D scene from primitives.
- [`viz.Primitive`](viz.Primitive.md) — An immutable 2D scene primitive: the value of `point`, `line`, `circle`, `text`, `group`, ...
- [`viz.Style`](viz.Style-class.md) — A partial drawing style (stroke, fill, width, opacity, dash, ...); unspecified properties inherit from the group.
- [`viz.style`](viz.style.md) — A `Style` value: stroke, fill, width, opacity, dash, linecap, linejoin, size, font_size.
- [`viz.Transform`](viz.Transform.md) — An SVG-style affine matrix (a, b, c, d, e, f); `A @ B` applies B first.
- [`viz.translate`](viz.translate.md) — A `Transform` translating by (x, y).
- [`viz.rotate`](viz.rotate.md) — A `Transform` rotating by an angle in radians, counterclockwise.
- [`viz.scale`](viz.scale.md) — A `Transform` scaling by x (and y; default y = x).
- [`viz.point`](viz.point.md) — A point marker (size is the marker radius).
- [`viz.line`](viz.line.md) — An open polyline through the points.
- [`viz.arrow`](viz.arrow.md) — A line with a filled arrowhead.
- [`viz.polygon`](viz.polygon.md) — A closed polygon, optionally filled.
- [`viz.rectangle`](viz.rectangle.md) — A rectangle from two opposite corners.
- [`viz.circle`](viz.circle.md) — An exact circle (the boundary).
- [`viz.ellipse`](viz.ellipse.md) — An exact ellipse with radii (rx, ry); shear and reflection by transform are supported.
- [`viz.disk`](viz.disk.md) — A filled disk (the interior of a circle) with a center and a radius.
- [`viz.path`](viz.path.md) — A path of typed commands M, L, Q, C, Z (raw SVG path strings are refused).
- [`viz.bezier`](viz.bezier.md) — A quadratic (3 points) or cubic (4 points) Bezier curve.
- [`viz.text`](viz.text.md) — Text at a position; `math=True` typesets LaTeX as vector paths.
- [`viz.annotation`](viz.annotation.md) — A label and its arrow placed together; the arrow stays aimed at the target.
- [`viz.image`](viz.image.md) — An embedded local raster (PNG, JPEG or WebP bytes or path) stretched to an extent; at most 250 KB.
- [`viz.group`](viz.group.md) — A group of primitives sharing style, transform and clip.

## Python: 3D scenes

- [`viz.graphics3d`](viz.graphics3d.md) — a 3D scene from primitives.
- [`viz.Primitive3D`](viz.Primitive3D.md) — An immutable 3D scene primitive: the value of `point3d`, `sphere`, `cuboid`, `group3d`, ...
- [`viz.Transform3D`](viz.Transform3D.md) — A row-major 4 x 4 affine matrix for 3D groups; `A @ B` applies B first.
- [`viz.translate3d`](viz.translate3d.md) — A `Transform3D` translating by (x, y, z).
- [`viz.rotate3d`](viz.rotate3d.md) — A `Transform3D` rotating by an angle (radians) about an axis (default z).
- [`viz.scale3d`](viz.scale3d.md) — A `Transform3D` scaling by x (and y, z; default all equal).
- [`viz.camera3d`](viz.camera3d.md) — A typed perspective or orthographic camera (position, target, up, zoom, fov), in normalized scene units.
- [`viz.light3d`](viz.light3d.md) — An ambient, directional or point light in normalized scene units.
- [`viz.clip_plane`](viz.clip_plane.md) — A clipping/section plane: keeps normal . position >= offset; sections intersect the original mesh.
- [`viz.point3d`](viz.point3d.md) — A point marker at a 3D position (size and color through the style options).
- [`viz.line3d`](viz.line3d.md) — A 3D polyline through a list of points, drawn with a screen-width stroke.
- [`viz.arrow3d`](viz.arrow3d.md) — A line shaft with a cone head.
- [`viz.sphere`](viz.sphere.md) — A tessellated sphere.
- [`viz.cuboid`](viz.cuboid.md) — A box from two opposite corners.
- [`viz.cylinder`](viz.cylinder.md) — A cylinder between two points.
- [`viz.cone`](viz.cone.md) — A cone from base to apex.
- [`viz.polygon3d`](viz.polygon3d.md) — A planar polygon (boundary triangulation; use `mesh` for explicit triangles).
- [`viz.text3d`](viz.text3d.md) — Text (plain or TeX) projected from a world-space anchor.
- [`viz.group3d`](viz.group3d.md) — A group of 3D primitives with a hierarchical affine transform and metadata.

## Python: composition and interaction

- [`viz.grid`](viz.grid.md) — a document of figures in a grid.
- [`viz.overlay`](viz.overlay.md) — figures in one coordinate system.
- [`viz.inset`](viz.inset.md) — a detail figure inside the base plot area.
- [`viz.colorbar`](viz.colorbar.md) — a continuous color mapping declaration.
- [`viz.ColorBar`](viz.ColorBar-class.md) — A declared continuous scalar color mapping; the value of `colorbar`.
- [`slider`](slider.md) — a bounded numeric control, starting at lower.
- [`viz.Slider`](viz.Slider.md) — A bounded numeric control value (minimum, maximum, value, step); made by `slider`.
- [`viz.selector`](viz.selector.md) — a finite numeric choice control.
- [`viz.Selector`](viz.Selector-class.md) — A finite numeric choice control (values, optional labels); the value of `selector`.
- [`viz.locator`](viz.locator.md) — a draggable handle bound to two bounded parameters.
- [`viz.probe`](viz.probe.md) — A pinned data coordinate (x, y); its values are recomputed from the local program.
- [`viz.animate`](viz.animate.md) — a parameter sweep, started by the viewer's Play button.

## Python: algebra and proof diagrams

- [`viz.expression_graph`](viz.expression_graph.md) — the hash-consed expression DAG.
- [`viz.tensor_network`](viz.tensor_network.md) — a typed tensor network diagram.
- [`viz.rewrite_step`](viz.rewrite_step.md) — Record a before/after pair; it is checked only through a supported core operation (tensor certificate or native action replay).
- [`viz.rewrite_diff`](viz.rewrite_diff.md) — A one-step comparison diagram of two expressions.
- [`viz.proof_history`](viz.proof_history.md) — A scrubbable diagram of recorded steps (at most 64).
- [`viz.strategy_trace`](viz.strategy_trace.md) — Adapt a `simplify(report=True)` trace into a timeline; missing timings stay 'not recorded'.
- [`viz.diagram_source`](viz.diagram_source.md) — Restore the exact source expression of a portable diagram, with typed slots and binders.
- [`viz.recheck_diagram`](viz.recheck_diagram.md) — Re-run a diagram's recorded checks in Python (never done by the browser); one boolean per step.
- [`viz.DiagramStep`](viz.DiagramStep.md) — One recorded step of a rewrite comparison or proof history; the value of `rewrite_step`.

## Python: figures, large data and publication

- [`viz.Figure`](viz.Figure.md) — an immutable figure: a VisualSpec plus methods to view, save and compose it.
- [`viz.VisualSpec`](viz.VisualSpec.md) — The immutable canonical JSON value of a figure; `to_dict()` returns a copy, `to_json()` the text.
- [`viz.large_list_plot`](viz.large_list_plot.md) — up to 200 000 finite pairs, packed.
- [`viz.large_heatmap`](viz.large_heatmap.md) — A finite regular grid (up to 1024 x 1024) with semantic zoom: tiles carry exact source-cell means and counts.
- [`viz.unpack_data`](viz.unpack_data.md) — The original rows of a packed figure, never the display aggregation.
- [`viz.verify_publication`](viz.verify_publication.md) — Check a published bundle directory offline, without executing its HTML or loading a kernel.
- [`viz.with_numeric_backend`](viz.with_numeric_backend.md) — Request the optional bounded WASM arithmetic backend; unsupported programs keep the JavaScript interpreter.
- [`viz.wolfbook_adapter`](viz.wolfbook_adapter.md) — The path of the installed Wolfram/Wolfbook adapter file (`WolfViz.wl`); load it with `Get[path]`.
- [`viz.function_support`](viz.function_support.md) — The native function catalogue with the browser float64 coverage by head name.

## Tutorial

```python
from wolfsymb import symbols, sin, viz
x, a = symbols("x a")
fig = viz.explore(sin(a*x), x=(-6, 6), parameters={a: viz.slider(0.2, 5, value=1.5)}, title="sine")
fig.save("sine.html")          # interactive, offline
```

```ws
f := plot(sin(a x), {x, -6, 6}, "parameters" -> {a -> slider(1/5, 5, 3/2)})
savePlot(f, "sine.html")
```
