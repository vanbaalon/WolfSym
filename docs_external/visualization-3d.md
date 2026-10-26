# Core 3D graphics

The 3D layer (Stage 5) provides native-expression surfaces, parametric surfaces and curves, indexed
meshes, supplied point clouds and 3D drawing primitives. Figures retain their
symbolic sources and run offline after export. Three.js 0.186.1, its camera
controls and ray caster are bundled with the renderer; mathematical labels use
the bundled MathJax SVG glyphs. No kernel, server, CDN, font download or TeX
installation is required in the browser.
Every function named here has a reference page with its options and executed examples: see the [plotting reference](reference/guide-visualization.md).

![Interactive native-expression surface](images/stage5-surface.png)

## Surfaces and curves

```python
from wolfsymb import symbols, sin, cos, rational
from wolfsymb import viz

x, y, a, t, u, v = symbols('x y a t u v')
fig = viz.surface(
    sin(a*x)*cos(y), x=(-3, 3), y=(-3, 3),
    parameters={a: viz.slider(.25, 2.5, value=1)},
    resolution=40, title=r'z=\sin(ax)\cos(y)',
    color='#326bc4',
).interact(animation=viz.animate(a, seconds=6))
fig.save('surface.html')
fig.save('surface.svg')

helix = viz.parametric3d(
    [cos(t), sin(t), t/4], t=(t, 0, 12),
    resolution=400, label=r'(\cos t,\sin t,t/4)',
)

torus = viz.parametric_surface(
    [(2+rational(3,5)*cos(v))*cos(u),
     (2+rational(3,5)*cos(v))*sin(u), rational(3,5)*sin(v)],
    u=(u, 0, 6.283185307179586), v=(v, 0, 6.283185307179586),
    resolution=40, color='#168574',
)
```

Expressions use the existing native WolfSymb API and exact arithmetic: use
`rational(3,5)` inside an expression in place of a Python float. Numerical
coordinates, bounds and camera settings accept finite floats or native real
constants. Explicit variable/range tuples preserve symbols with assumptions or
nonstandard names. Surface variables can also be passed as `variable_x` and
`variable_y`; parametric surfaces use `variable_u`/`variable_v`, and curves use
`variable`. Native parameter identity and context are retained in the spec.

`surface` builds `(x,y,f(x,y))`; `parametric_surface` samples three outputs over
two parameters, and `parametric3d` samples three outputs over one parameter.
Selectors, bounded sliders, fixed numeric parameters and declared animation use
the same local interpreter as 2D plots. Re/Im/Abs/Arg projections can use complex
intermediate evaluation while the resulting coordinates must be real. Undefined,
nonfinite or nonreal coordinate samples leave gaps. Supplied meshes and point
clouds need no expression evaluator.

![Parametric torus](images/stage5-parametric-surface.png)

## Meshes, points and primitives

```python
mesh = viz.mesh(
    [(0, 0, 1), (-1, -1, 0), (1, -1, 0), (0, 1, 0)],
    [(0, 1, 2), (0, 2, 3), (0, 3, 1), (1, 3, 2)],
    ids=['side:0', 'side:1', 'side:2', 'base'],
    color='#8354ac', label=r'\text{indexed mesh}',
)
cloud = viz.list_plot3d(
    [(0, 0, 0), (1, 1, 2), (2, -1, 1)],
    ids=['row:A', 'row:B', 'row:C'], size=5, color='#168574',
)
scene = viz.graphics3d([
    viz.sphere((-1, 0, 0), .6, color='#168574'),
    viz.cuboid((0, -.5, -.5), (1, .5, .5), color='#326bc4'),
    viz.cylinder((1.5, 0, -.5), (1.5, 0, .5), .25),
    viz.arrow3d((0, 0, 0), (0, 0, 1.5), color='#b94d31'),
    viz.text3d(r'\boldsymbol{r}_0', (0, 0, 1.5), occlude=False),
])
```

| API | Meaning |
|---|---|
| `graphics3d` | Immutable 3D scene from primitives. |
| `mesh(vertices, faces, ids=...)` | Indexed triangles; faces have three distinct valid vertex indices. Optional IDs identify supplied faces. |
| `list_plot3d(points, ids=...)` | Supplied coordinates with stable row identities and screen-sized markers. |
| `point3d`, `line3d` | User geometry: points and polylines. |
| `arrow3d` | Line shaft with a geometric cone head. |
| `sphere`, `cuboid`, `cylinder`, `cone` | Tessellated solids from Three.js geometry constructors. |
| `polygon3d` | Boundary triangulation through Three.js ShapeUtils; use simple planar boundaries or supply explicit triangles with `mesh`. |
| `text3d` | Plain text or offline TeX projected from a world-space anchor. |
| `group3d` | Hierarchical affine transforms and metadata for primitive groups. |
| `translate3d`, `rotate3d`, `scale3d`, `Transform3D` | Row-major affine transforms; `A @ B` applies B first. Rotation angles use radians. |
| `camera3d` | Typed perspective or orthographic camera. |

Leaf styles accept `color`, `opacity` and `wireframe`; points use `size`, and
lines use `width`. Text accepts `font_size` from 8 to 64 pixels. Group opacity
multiplies descendant opacity. Colours are bounded literal CSS colours. Transparency uses
Three.js object sorting and does not provide order-independent blending.
3D curves and line primitives use Three.js screen-space triangle strips, so
requested line thickness works across WebGL implementations. Meshes have a
small polygon depth offset and lines a small forward bias to keep coincident
surface curves legible while retaining depth occlusion. SVG exports keep native
vector strokes. Use `line_width=4` for `parametric3d`; `width` sets figure width.
Primitive `line3d` and `arrow3d` continue to accept `width`. Points use screen-sized
square glyphs in both backends. Degenerate triangles are excluded and counted.

```python
move = viz.translate3d(2, 0, 1) @ viz.rotate3d(.4, axis=(0, 0, 1))
scene = viz.graphics3d([
    viz.group3d(viz.cuboid(), viz.sphere((0, 0, 1.5), .4), transform=move)
])
# Plot/mesh constructors also accept a per-object transform.
```

Figures accept `with_primitives` for 3D annotations. The original figure remains
unchanged. The scene limit is 128 nodes, 32 anchored text labels, depth 8,
32,768 source/sample vertices and 65,536 source triangles. Portable specs remain
at most 1 MB. Surface resolution is 4–96 cells per parameter; curves use 8–2048
segments. The default surface resolution is 32 and default curve resolution 256.

![3D primitives](images/stage5-primitives.png)

## Camera and minimal interface

The toolbar retains three buttons (zoom out, zoom in, reset), plus **View**,
**Export** and **Interact** menus. Drag to orbit, wheel/pinch to zoom, and use
Shift/Ctrl/right drag or a two-finger move to pan. Tab can focus the plot;
arrows pan, plus/minus zoom and Home resets. View contains:

- Perspective/orthographic projection and isometric/front/top orientations.
- Editable x/y/z bounds, with finite increasing ranges checked before applying.
- Fit 3D to visible sampled geometry, Use GPU, and a collapsed Objects list with
  visibility controls for every node. The on-plot legend is a compact four-entry
  summary; the Objects list exposes the complete scene.

![Compact camera and range controls](images/stage5-camera-controls.png)

Default camera framing fits the initial bounding box. Bounds normalize to
centered scene units using one uniform scale, preserving the aspect of world
coordinates. Camera position and target use these normalized scene units;
`up=(0,0,1)` makes z vertical. User-specified cameras retain their settings:

```python
viz.surface(sin(x+y), camera=viz.camera3d(
    projection='orthographic', position=(3, -4, 3), target=(0, 0, 0), zoom=1.2,
))
```

Axis bounds crop triangles, line segments and supplied points consistently for
WebGL, picking and projected-vector export. Cropping a solid leaves an open
cut; it does not construct a cap or a new watertight mesh. Advanced arbitrary
clipping planes and slice geometry belong to Stage 6. Fit 3D uses sampled
coordinates; it is not a global extrema calculation. Parameter changes preserve
the chosen camera and bounds, so a growing surface can require Fit 3D.

Titles, axis labels, annotations, legends and tooltip formulas use vector math.
Annotations follow the 3D anchor as the camera moves; opaque geometry can occlude
a label when `occlude=True`. Projected edge avoidance and the existing label
placement algorithm keep labels and leaders away from geometry when space
permits. Crowded layouts retain conflict diagnostics. Axis ticks use outward
placements, and dimensions that are almost aligned with the viewing direction
are omitted to avoid piling labels on one position. This is layout assistance,
not a guarantee that every dense annotated view has a collision-free placement.

## Colored lights and responsive motion

Default lighting uses low neutral ambient light with a warm key, cool fill and
pink rim, making changes of surface orientation easier to see. The folded
**View → Lighting** section offers Warm / cool and Neutral presets, individual
color swatches and intensity sliders. It adds no toolbar buttons. Light changes
update the existing scene without numeric resampling. They participate in undo,
JSON/HTML snapshots and mixed-document state.

```python
lights = [
    viz.light3d('ambient', color='#ffffff', intensity=.25),
    viz.light3d('directional', color='#ffd0a0', intensity=2,
                position=(3, -4, 6)),
    viz.light3d('directional', color='#88baff', intensity=1.2,
                position=(-4, -1, 2)),
    viz.light3d('point', color='#ff99bb', intensity=8,
                position=(1, 3, 2)),
]
fig = viz.surface(sin(x)*cos(y), lights=lights)
curve = viz.parametric3d([cos(t), sin(t), t/4], t=(t, 0, 6), line_width=4)
```

At most eight lights are supported, each with intensity 0–10. Directional
positions specify directions from the scene origin; point positions use the
same normalized scene units as the camera. Ambient positions are ignored.
Point lights use inverse-square attenuation in WebGL. The SVG painter uses its
simpler point-light approximation; choose raster SVG for GPU lighting parity.
Light settings survive exports; legacy v5 files without them use the defaults.
A 3D overlay inherits the first figure's lights or accepts an explicit `lights=`
override.

![Colored-light controls](images/stage5-lighting-controls.png)

![A thick curve on the shaded surface](images/stage5-surface-curve.png)

During camera motion labels and axes use fast projection; expensive geometry
collision routing and occlusion resume 150 ms after motion stops. Hidden source
inspectors are not rebuilt per frame. The settled layout and all publication
exports retain collision routing. Routing checks a bounded projected edge sample
(about 540 edges per mesh), rather than every triangle edge. Camera gestures do
not rebuild geometry or run the numerical sampler.

The local 60-frame Chromium/WebGL2 benchmark on the reference surface improved
from a median 146.7 ms to 16.7 ms per frame (p95 157.4 ms to 17.2 ms).
These measurements describe that fixture and machine, not a universal frame-rate
guarantee; the before/after record is in
[visualization-stage5-motion.json](visualization-stage5-motion.json).

## Picking, state and composition

Click a visible object to inspect its identifier, world coordinates, supplied
face/point identity, source program/context, parameters and trust category.
The selected object is highlighted. The inspector preserves the pick point and
the parameter values at that click; these can differ from later animated values.
The persisted selection identifies the object. Generated sample/cell identities
include sampling resolution and are not supplied dataset row identities.
Ray casting respects the currently cropped geometry. It does not solve an
analytic equation or certify that the mesh exhausts the original surface.

```python
combined = viz.overlay(torus, helix)  # one 3D coordinate system
section = viz.plot(sin(a*x), x=(-3, 3),
                   parameters={a: viz.slider(.25, 2.5, value=1)})
viz.grid([fig, section], names=['3D surface', '2D section'],
         width=1200, height=640).save('mixed.html')
```

3D overlay remaps node and native parameter identities and records original
sources. Matching controls share values; `shared_parameters=False` separates
them. 2D and 3D leaves combine in a grid or inset, with one document toolbar and
shared native controls. Their coordinate systems remain separate: shared 2D axis
groups cannot include 3D panels. The active 3D panel exposes its camera controls
through the document's View menu. Camera, bounds, visibility, parameters and
selected object participate in Stage 4 undo/redo, animation and portable replay.
HTML and JSON reopen at the saved view with playback paused.

![Shared controls in a mixed 2D/3D document](images/stage5-mixed-document.png)

![Shared camera controls](images/stage5-mixed-controls.png)

## WebGL, workers and recovery

[Three.js WebGLRenderer](https://threejs.org/docs/pages/WebGLRenderer.html),
[OrbitControls](https://threejs.org/docs/pages/OrbitControls.html) and
[Raycaster](https://threejs.org/docs/pages/Raycaster.html) provide rendering,
camera gestures and object intersection. No external assets are loaded. A view
holds at most four WebGL contexts. Additional/offscreen views keep their CPU
scene and fall back to projected vectors; Use GPU or interaction can promote
one again. Offscreen contexts are released and rendering is on demand.
Independent sandboxed notebook HTML outputs keep their own view-local pool;
host-wide coordination remains part of Stage 10 integration.

Context loss retains the spec, camera, parameters, selection and CPU geometry,
and switches to projected vectors. Restoration reuploads Three.js buffers and
returns to WebGL. Tests exercise a real `WEBGL_lose_context` loss/restore cycle
and verify that the view state is unchanged. WebGL2-unavailable browsers retain
a slower projected-vector viewer with camera controls and export.

![Offline projected-vector fallback](images/stage5-vector-fallback.png)

Numeric geometry runs in cancellable offline Blob workers with Stage 4 request
fencing and bounded render caches. Camera gestures transform existing geometry
without numerical resampling. A separate bounded worker geometry cache reuses
world coordinates across projection changes. Preview surfaces use up to 16 cells
per parameter, then refine to the declared resolution after 120 ms of inactivity.
Older parameter results cannot replace the latest requested geometry. Hover is
disabled while numerical geometry is pending. Export waits for the current
geometry; if it changes during that wait, the export reports the race instead of
silently freezing mismatched values.

Sampling uses float64. Three.js stores normalized render vertices in float32;
this is explicit in export metadata. Bounds, programs, original supplied data and
world-space source coordinates stay in the portable spec. Fixed-grid sampling,
guard sign/branch checks and skipped cells do not prove global completeness or
topology. Narrow unsampled features and discontinuities can remain unresolved.
No arbitrary shader, HTML, JavaScript, image URL or kernel callback is accepted
as scene content.

## Vector and raster publication export

| Format | Actual representation |
|---|---|
| Python `save('.svg')` / browser **Vector SVG** | Projected triangle/line/point paths from [Three.js SVGRenderer](https://threejs.org/docs/pages/SVGRenderer.html), with vector math glyphs and source metadata. No GPU is required. |
| Browser **Raster SVG** | PNG of the current WebGL scene embedded in SVG, with vector math/axis overlays. The manifest names the rasterized scene objects. |
| Browser **PNG** | Raster image of scene and labels, bounded to 16 million pixels. |
| Python `save('.pdf')` / `save('.png')` | Existing optional CairoSVG pipeline applied to projected vector SVG, with a companion manifest. |
| HTML / JSON | Semantic scene, programs, native provenance, view state and replay journal. |

Projected SVG uses painter depth sorting and flat lighting. Intersections,
transparency and shading can differ from WebGL's depth-buffered view; there are
no textures or shadows. Its manifest records these limits. Raster SVG captures
the GPU view when that visual parity matters. Large vector point clouds and
meshes cost more time and memory than the GPU representation. Export diagnostics
list precision, normalization, bounds, camera, source nodes, parameters, retained
IDs, sample counts, skipped cells, degenerate triangles, label placement and
rasterized layers. No 3D content is silently called vector when it is rasterized.

## Reference gallery and acceptance

```sh
python examples/graphics_3d.py --output gallery --images docs_external/images
cd graphics && npm run typecheck && npm test && npm run test:browser
```

Nine offline pages cover native surfaces, a parametric torus, a helix, primitives,
a supplied indexed mesh, a point cloud, 3D overlay, mixed 2D/3D composition and a
guarded pole surface. The schema is `wolfsymb.visual/5`; v3 documents accept v5
leaves alongside existing 2D figures. Stage 6 will add advanced 3D fields, slices,
arbitrary clipping planes, supported implicit surfaces and volume views.

Acceptance passed **195 Python, 56 runtime and 39 Chromium browser tests**
(290 total), type checking, isolated-wheel API/browser checks, desktop/narrow
visual review and Poppler-rendered PDF review. Full metrics, budgets, precision
and recovery evidence are in
[visualization-stage5-acceptance.json](visualization-stage5-acceptance.json).
