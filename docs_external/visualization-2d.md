# Scientific 2D graphics

This guide covers the scientific, statistical and supplied-data views of the
scene and composition system (built in Stage 3 of the [roadmap](visualization-roadmap.md)). Every saved HTML page includes its evaluator,
MathJax SVG glyphs and data. Ordinary interactions require no kernel, network,
CDN, Python server or map service.
Every function named here has a reference page with its options and executed examples: see the [plotting reference](reference/guide-visualization.md).

The runnable reference is [`examples/graphics_2d.py`](../examples/graphics_2d.py).
It generates **58 panels on eight offline pages**, plus a standalone density /
contour example with a shared slider. The images below are actual renderer
exports, regenerated from that example. They are not interface mockups.

```python
from wolfsymb import symbol, sin, cos, log
from wolfsymb import viz
x, y, z, a = (symbol(n) for n in ('x', 'y', 'z', 'a'))
controls = {a: viz.slider(.2, 3, value=1)}
f = sin(a*x)*cos(y)
figure = viz.overlay(
    viz.density(f, x=(-3,3), y=(-3,3), parameters=controls),
    viz.contour(f, x=(-3,3), y=(-3,3), parameters=controls,
                levels=[-.75,-.25,.25,.75], show_colorbar=False),
)
figure.save('field.html')
viz.complex_plot(log(z), x=(-2,2), y=(-2,2)).save('log.html')
```

Use exact native constants in symbolic expressions: `rational(15,100)*y`,
not `.15*y`. Dataset coordinates and slider bounds are numerical and accept
ordinary finite Python numbers. Native expressions retain their context,
assumptions, stable expression hashes and LaTeX source.

## Camera and inspection

Scroll or pinch to zoom, drag to pan, use `+` / `−` or arrow keys, and press
Home to reset. **View** contains direct x/y bounds, Fit y and aspect control.
Nonlinear axes zoom in transformed coordinates; logarithmic bounds must be
positive. Equal physical aspect is disabled for nonlinear scales. Fit y fits
visible data/curve samples; a two-dimensional field restores its declared y
extent. Parameter edits and viewport changes resample analytic fields locally.
An explicit dataset keeps its original observations.

One compact toolbar controls the active panel in a composition. Shared
parameters, overlays, grids, insets and linked axes work with scientific
leaves; linked axes require matching scale definitions. Snapshots retain the
actual viewport, hidden layers and current parameter values. Click to inspect
point IDs, parameter coordinates, complex components, supplied uncertainty,
source and sampling diagnostics. Hover formulas are typeset as math.

## Curves, data and uncertainty

| Constructors | Inputs and behavior |
|---|---|
| `plot`, `explore` | Native real functions; real projections/phase; optional `xscale`, `yscale`, `ticks`, `units`. The original adaptive 1D evaluator remains available for elementary curves. |
| `parametric([fx,fy], t=(t,lo,hi))` | Retained two-output program; closed/self-intersecting curves. `orientation=True`, `color_by=expr`, `resolution=16..256`; scalar coloring shares its colorbar. |
| `polar(radius, theta=(theta,lo,hi))` | Radians; negative radius maps through the usual Cartesian convention. `list_polar(..., degrees=True)` also supports supplied degree data. |
| `list_plot`, `list_line`, `step`, `stem`, `area`, `bubble` | Coordinate rows, irregular x positions, stable `ids`, missing rows/values. `mode='lollipop'` is available on `list_plot`; step uses the previous y until the next x. Bubble radius is proportional to the square root of supplied size. |
| `fill_between`, `stacked_curves`, `stacked_area` | Retained analytic ribbons, cumulative analytic ribbons, or supplied nonnegative stacked series. `stacked_area(..., normalize=True)` normalizes by each column total. |
| `errorbar`, `band`, `covariance_ellipse` | Symmetric/asymmetric x/y errors; rows `(x,lower,upper)`; sample covariance ellipse with explicit `sigma`. These represent supplied/estimated uncertainty, not certified numerical error bounds. |

![Curves, data, uncertainty and log scales](images/visualization-stage3/curves.png)

`xscale`/`yscale` accept `linear`, `log`, `symlog` or a descriptor such as
`{'type':'symlog','threshold':2}`. Explicit ticks are `{'x': [[value,label], ...]}`.
Units are display metadata; plotting does not claim dimensional checking or
unit conversion. Finite data outside a log scale's positive domain is omitted.

## Fields, contours, implicit curves and regions

| Constructors | Inputs and behavior |
|---|---|
| `density`, `contour`, `contourf` | Native `f(x,y)` and explicit `x`, `y` ranges. Levels may be explicit or an automatic count. `labels=True` labels isolines. |
| `implicit(f, level=0)` | Sampled `f(x,y)=level`, including disconnected components. No root-isolation or topology guarantee. |
| `region(condition)` | Compose `lt`, `le`, `gt`, `ge`, `eq` with `&`, `|`, `~`; solid inclusive/equality boundaries, dashed strict boundaries; optional `hatch=True`. |
| `heatmap`, `matrix_plot`, `sparsity`, `categorical_heatmap` | Cell data, masks and explicit categorical order/colors. Nearest cell sampling by default. Supply nonuniform cell edges in x/y. |
| `list_contour`, `list_contourf` | Scalar node grid with bilinear interpolation; optional nonuniform node coordinates. |
| `triangulation`, `tripcolor`, `tricontour`, `tricontourf` | `(x,y,value)` vertices with supplied connectivity or deterministic bounded Delaunay triangulation. Supplied triangles preserve declared holes; no extrapolation beyond the mesh. |

```python
from wolfsymb import and_, gt, le
annulus = and_(gt(x*x+y*y, 1), le(x*x+y*y, 4))
viz.region(annulus, x=(-3,3), y=(-3,3), hatch=True)
viz.density(sin(x)*cos(y), x=(-3,3), y=(-3,3),
            mask=gt(x*x+y*y, 1), colors='diverging',
            color_range=(-1,1))
viz.heatmap([[1,2],[3,None]], x=[0,1,4], y=[0,2,3])
```

![Fields, regions, grids and meshes](images/visualization-stage3/fields.png)

Color options are `colors`, `color_range`, `norm` (`linear`, `log`, `symlog`,
`cyclic`), and `show_colorbar`. A field's default range is estimated from a
9×9 creation-time grid and retained; use `color_range` for comparable panels
or known extrema. The colorbar consumes the actual layer mapping. Categorical
heatmaps retain labels and discrete palette ownership. Density grids are
explicit raster layers; line/filled contours and mesh bands are vector paths.

Contour extraction splits each grid cell around its evaluated center and
linearly interpolates triangle edges. Masked, nonfinite, declared singular and
branch-cut cells are skipped and counted. This resolves ordinary saddle
ambiguity at the sampled scale; it cannot certify small components, tangencies,
isolated equality points, singular intersections or unsampled oscillations.
Region boundaries are sampled numerical curves; a strict/inclusive style
records semantics without pretending the raster fill is an exact set.

## Vector, flow and local ODE views

`vector([u,v])`, `stream([u,v])`, `stream_density([u,v])`, `lic([u,v])` and
`phase_portrait([dx,dy], initial_conditions=...)` accept native planar fields.
`vector_data(x_nodes,y_nodes,u_grid,v_grid, mode=...)` accepts supplied fields.
Arrows can normalize their displayed length; the scalar mapping is speed.
Stream-density combines the speed raster with trajectories. `flow_color=True`
colors trajectories by speed; `arrows=False` hides direction arrows.

![Vector, flow, ODE and LIC views](images/visualization-stage3/flows.png)

Streamlines integrate the normalized field in both directions. Phase portraits
integrate physical time, show initial conditions, and retain duration and
termination details. Both use adaptive RK4 with step doubling, a tolerance of
`1e-4 × viewport diagonal`, a step budget, and explicit invalid/stagnation/
boundary/duration termination. LIC uses deterministic seeded noise and a
bounded 24-step convolution. These are sampled trajectories, not validated ODE
solutions or closed-orbit certificates.

## Complex views

`complex_list`, `complex_parametric`, `complex_grid`, `re_im`, `abs_arg`,
`complex_plot`, `complex_density`, `complex_contour` and `complex_heatmap`
cover complex data, paths/maps, components and domain coloring.

![Principal-branch complex views](images/visualization-stage3/complex.png)

Component choices are `re`, `im`, `abs`, `logabs`, `arg`. Domain coloring uses
phase hue and modulus brightness/rings. Undefined argument at zero is masked.
The negative real axis uses the principal value approached from `+i0`; nearby
upper/lower values remain distinct. Known local log/root/inverse-function
branch factors and wrapped phase detect sampled seam crossings. Their cells
or curve segments are omitted. The interpreter supports arithmetic, elementary
real/complex functions and typed core `re`, `im`, `conjugate`, `abs`, `arg`,
`atan2`. Arbitrary symbolic functions, Gamma/HPL/MPL and host-only numerical
services do not acquire browser support automatically. Unsupported lowering
fails during construction. Advanced sheet continuation remains Stage 7.

## Statistics and summaries

`histogram` supports explicit edges/count, nonnegative weights, `count`,
`probability` and `density` normalization. Bins are left-closed/right-open,
with the last right edge included. Outside mass is recorded. `ecdf` and
`survival` are right-continuous weighted step functions. `kde` uses Gaussian
kernels with explicit bandwidth or a recorded effective-sample-size Silverman
rule. `box` uses interpolated `(n−1)p` quartiles and Tukey 1.5-IQR whiskers;
`violin` records its kernel and bandwidth. `quantile`, `rug`, `qq`, `pp` and
`residual` retain their definitions and prepared values. QQ/PP accept reference
samples or a standard normal model; no implicit fitting is claimed.

![Statistical views](images/visualization-stage3/statistics.png)

Bivariate constructors are `histogram2d`, `density_histogram`, `hexbin`,
`kde2d(..., contours=True/False)`, `joint_plot` and `correlation`.
Count/weight conservation is checked; constant-column correlations are masked.
`bar` supports grouped, stacked, normalized and horizontal layouts; signed
stacks use separate positive/negative baselines. `pie(..., donut=...)` and
`mosaic` record their angle/area definitions. Bubble/dot views use the series
layer. Statistical preprocessing occurs at figure creation; camera operations
inspect/transform that retained data and do not silently rebin it.

![Categorical and summary charts](images/visualization-stage3/summaries.png)

## Time, coordinates, relations and spatial data

`time_series`, `timeline`, `ohlc` and `calendar_heatmap` retain supplied time
values and observation IDs. Time coordinates are Unix seconds; naive dates use
an explicit IANA timezone (UTC by default). Calendar grids use the Gregorian
calendar and Monday-first weeks. Ambiguous local times should be supplied with
an explicit UTC offset/fold; no market-calendar or financial inference occurs.

`ternary` normalizes nonnegative triples; `radar` and `parallel` retain each
axis range; `smith` uses `Γ=(z/Z0−1)/(z/Z0+1)` with an explicit positive
reference. The inverse coordinates/data are retained for inspection rather
than inferred from a screenshot.

![Time and specialized coordinate views](images/visualization-stage3/coordinates.png)

`graph` accepts stable nodes, edges and weights, with supplied positions or a
stable circle layout. `tree` validates a rooted acyclic tree; `dendrogram`
accepts ascending linkage data. `sankey` uses a stable topological-column
layout, positive DAG edges and conserved internal flow; add explicit source/
sink edges to represent losses. `chord` accepts symmetric nonnegative matrices.
These are ordinary data graphs; proof/tensor semantics remain Stage 8.

`spatial` and `choropleth` accept supplied GeoJSON points, lines, polygons,
multi-geometries and holes. `project` supports identity, equirectangular degrees
and Web Mercator metres, with an inverse. Mercator latitudes are bounded by
85.05112878°. Antimeridian lines split; polygon rings must be pre-split at the
seam. No tiles, geocoding, geometry repair or remote map dependency is implied.

![Relation and supplied spatial views](images/visualization-stage3/relations.png)

## Portability, exports and limits

Scientific leaves use `wolfsymb.visual/4`; v1/v2 remain readable, and v3
composition documents accept all three leaf versions. The formal v4 schema
ships beside v1/v2/v3; Python and TypeScript runtime validation additionally
enforce reference, identity, mode and aggregate constraints. Typed layer
extensions use the existing scene/data/program vocabulary; executable
callbacks, user code, external images and arbitrary SVG/HTML are rejected.

SVG/PDF keep axes, guides, paths and math glyphs vector. Density/domain-color/
LIC and dense supplied scalar views can be raster images inside that export;
`rasterized_layers` identifies them. PNG rasterizes the final figure. Cairo
PDF/PNG export writes a companion manifest because those formats do not carry
the SVG metadata reliably. Browser SVG/PNG and HTML/JSON snapshots share the
same renderer and current state.

Current bounds include 1 MB/spec, 32 scientific layers/leaf, 20,000 data rows,
50,000 stored scientific vertices, 128×128 scalar grids, 32 contour levels,
512 instructions/program, 100,000 field evaluations, 100,000 generated path
vertices, and 25,000 generated nodes. Automatic Delaunay supports 500 distinct
points; supplied connectivity supports 5,000 points / 10,000 triangles.
Integration supports 32 seeds and 1,000 steps. Statistical KDE work is capped
at 2.5 million kernel terms. Scene-based summaries also obey the existing
512-node / 16,384-coordinate scene budget. Budget exhaustion reports partial
sampling; increasing resolution cannot establish mathematical completeness.

Stage 4 will add workers, cancellation, linked selection and richer local
interaction. Stage 5 starts 3D. The precise Stage 3 family coverage and remaining
specialist limitations are recorded in [visualization-stage3.md](visualization-stage3.md).

Unresolved contour/implicit cells have a faint amber overlay and are listed in
the inspector; explicit user masks remain holes. At most two colorbars are
shown per leaf; use panels or `show_colorbar=False` when composing more scalar
mappings in one view. Category labels are thinned/truncated to fit small panels;
the complete labels remain in the specification and inspector.

## Core integration and function coverage

The compiler consumes native core projections, predicates, Boolean constructors,
lazy piecewise and the function catalogue. Regions/masks accept native
wolfsymb.and_(wolfsymb.gt(...), wolfsymb.le(...)). The compatibility syntax
viz.lt(...) & viz.le(...) also constructs native predicates first.

Native piecewise evaluates only the selected branch offline. Logical masks use
Kleene false/true dominance when another operand is undefined; undecided results
remain invalid. Curves split at sampled piecewise branch changes; contours do
not interpolate false levels across different selected branches.

wolfsymb.function_catalogue() describes native support. viz.function_support()
adds browser_float64. Programs retain used heads' native domain, branch, trust
and evaluator metadata. Native Arb/C support never implies browser support:
Gamma exists in the core but its browser lowering is currently unavailable.

Native real scalar helpers floor, ceil, sign, min and max are lowered through
their core heads. Floor/ceil/sign curves split at sampled discontinuities;
min/max retain real ordered semantics. Values are checked against native Arb
evaluation, including negative inputs and zero.

![Native core piecewise and floor, evaluated offline](images/visualization-stage3/native-piecewise.png)
