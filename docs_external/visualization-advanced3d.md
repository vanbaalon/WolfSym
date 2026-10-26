# Advanced 3D fields, sections and volumes

The advanced 3D layer (Stage 6) extends the offline 3D scene with arbitrary half-space clipping,
mesh sections, scalar slices, sampled implicit surfaces, vector fields,
streamlines and regular scalar volumes. It retains the compact three-button
camera toolbar, offline vector mathematics, local workers, undo/replay,
composition and explicit export provenance. No running kernel or remote service
is used after HTML export. The reference generator is
[`graphics_advanced3d.py`](../examples/graphics_advanced3d.py).
Every function named here has a reference page with its options and executed examples: see the [plotting reference](reference/guide-visualization.md).

Gallery thumbnails and the reference generator's `--images` PNGs are captured
from the offline browser renderer. They retain the initial camera, colored
lighting, depth testing, LaTeX labels and actual GPU volume projection. The
gallery no longer uses projected SVG exports as if they were identical previews.
`thumbnails/manifest.json` records the renderer, image sizes and SHA-256 hashes
of each image, HTML page and source specification.

To regenerate the gallery, install the development browser toolchain in
`graphics/` (`npm ci` and `npx playwright install chromium`), then run:

```sh
.venv/bin/python examples/graphics_advanced3d.py --output advanced-3d-gallery --images docs_external/images
```

Capture waits for every panel's worker and WebGL scene to finish. It fails if
the GPU renderer is unavailable rather than silently substituting a different
representation. `--vector-previews` explicitly selects approximate SVG cards,
each marked **Approximate vector preview**; volume cards then show orthogonal
slices. Browser capture is a gallery development step, not a dependency of HTML
export or viewing the resulting gallery.

![Oblique clipping and mesh section](images/stage6-clipping.png)

## Clipping and mesh sections

```python
from wolfsymb import symbols, sin, cos, exp, rational
from wolfsymb import viz
x, y, z, a = symbols('x y z a')

plane = viz.clip_plane((1, 1, 0), .4)
figure = viz.surface((x*x-y*y)/3, clipping=[plane])
# A section without removing geometry:
section = viz.clip_plane((1, 0, 0), .5, clip=False, section=True)
figure = viz.surface((x*x-y*y)/3, clipping=[section])
```

A plane retains points satisfying **normal · world_position ≥ offset**.
`clip_plane` normalizes both normal and offset, preserving the supplied equation.
Up to four planes can be enabled independently. `clip` removes the negative
half-space; `section` draws intersections with the sampled mesh in `color`.
![Compact clipping controls](images/stage6-clipping-controls.png)

The **View → Fields & sections** foldout exposes enabled/clip/section toggles,
x/y/z or arbitrary normals and a bounded offset slider. Bounds and plane offsets
use world coordinates. Rotating a normal leaves its normalized offset unchanged.

CPU clipping supplies the same triangles, line segments and points to WebGL,
ray picking and SVG. Moving planes reuses sampled data and coalesces geometry
updates per animation frame. Intersections are piecewise-linear sections of the
sampled mesh, with source-qualified identities. They do not solve the original
analytic equation. Cuts remain open; no watertight caps are constructed.
Coplanar triangles do not produce a unique section line. Volume ray marches
support clipping, while section lines apply to mesh/slice geometry rather than
an implicitly invented volume mesh.

## Implicit surfaces

```python
sphere = viz.implicit_plot3d(
    x*x+y*y+z*z-a, x=(-1.6, 1.6), y=(-1.6, 1.6), z=(-1.6, 1.6),
    parameters={a: viz.slider(.3, 2, value=1)}, level=0, resolution=20,
    color_scale=viz.colorbar(-1, 1, label=r'\ell'), name='Sphere',
    title=r'x^2+y^2+z^2-a=\ell',
)
sphere.save('sphere.html')
```

`implicit_plot3d(f, level=ℓ)` approximates **f(x,y,z)=ℓ** by marching tetrahedra
on a regular grid. Six consistently chosen tetrahedra subdivide each cell;
intersection vertices on shared grid edges are reused. Level sliders reuse the
sample grid; parameter changes resample it in a cancellable worker. Preview
sampling uses up to 12 cells per spatial axis and refines after inactivity.

Invalid/nonreal samples, native guard sign changes and piecewise branch changes
leave cells open. Constant regions exactly at the level, tiny unsampled features
and singular cells are not certified surfaces. There is no global topology,
completeness, interval-enclosure or watertightness guarantee. Resolution is 2–24
cells per axis, default 20; native scalar programs and context hashes remain in
JSON. Real coordinate projections can use complex intermediates, as in 2D.

Without an explicit `color_scale`, an implicit surface uses its uniform `color`
and the Stage 5 colored lights. An explicit scale maps the current level to its
base surface color and shows a matching colorbar; lighting modulates brightness.

![Sampled implicit sphere](images/stage6-implicit-sphere.png)

![Sampled implicit torus](images/stage6-implicit-torus.png)

## Scalar slices and supplied grids

```python
scale = viz.colorbar(-2, 2, label=r'f',
                    colors=('#264b96', '#37b8b1', '#f5d06a'))
slice_figure = viz.slice_plot(
    sin(x)*cos(y)+z/2, x=(-2, 2), y=(-2, 2), z=(-2, 2),
    plane=viz.clip_plane((1, 1, 1), 0, clip=False),
    color_scale=scale, resolution=32, name='Scalar',
)
```

A scalar slice samples an arbitrary plane inside the declared box. The plane
basis covers the box projection, and cells clip to the exact box boundary.
Changing direction or offset updates the field locally. For a scalar slice,
only the supplied plane's normal and offset are used; its visibility is controlled
through Objects. Scalar faces are
unlit, with piecewise-constant triangle-average colors, so scene lighting does
not alter the color mapping. Resolution is 2–64, default 32. Clicking a slice
reports world coordinates and a local numeric program evaluation or supplied-grid
trilinear value, with its method named in the inspector.

`list_slice_plot(data)`, `list_isosurface(data)` and `list_volume_plot(data)`
accept regular grids in **data[z][y][x]** order. `x`, `y` and `z` specify the
world extents of the first/last sample on each uniformly spaced axis. Each
dimension is 2–32; at most 32,768 samples fit in one volume. Python `None` marks
missing values. Trilinear interpolation conservatively rejects cells containing
missing values or incompatible native branches/guards. Supplied data retain
row order and values, including NumPy array inputs; derived cell/interpolation identities are not dataset row
identities or exact analytic claims. Nonuniform grids must be resampled by the
caller; they are not silently treated as uniform.

![Oblique scalar slice](images/stage6-oblique-slice.png)

![Supplied slice with a missing-data mask](images/stage6-masked-slice.png)

![Slice plane controls](images/stage6-slice-controls.png)

## Vector fields and streamlines

```python
vectors = viz.vector_plot3d(
    [-y, x, z/3], resolution=5, vector_scale=.7,
    color_scale=viz.colorbar(0, 3, label=r'\|\boldsymbol{v}\|'),
)
streams = viz.stream_plot3d(
    [-y, x, rational(1, 4)],
    seeds=[(.5, 0, -1), (1, 0, -1)],
    z=(-1, 2), steps=256, step_size=.04, line_width=3,
    color_scale=viz.colorbar(0, 2, label=r'\|\boldsymbol{v}(\mathrm{seed})\|'),
)
```

`vector_plot3d([vx,vy,vz])` samples a 3D lattice. Arrow directions follow the
field, lengths are normalized to local lattice spacing times `vector_scale`,
and base colors encode magnitude on the declared scale. Zero vectors are
omitted. Shafts and heads are batched, rather than creating a separate draw
object per arrow. Resolution is 2–10, default 6; `vector_scale` is positive and
at most 2.

`stream_plot3d` integrates forward trajectories with fixed-step fourth-order
Runge–Kutta. `step_size` is physical integration time, not normalized arc length.
Each streamline uses the magnitude at its seed for its color. Curves stop at
bounds, stagnation, nonfinite/undefined values, detected guard/branch changes or
the step budget. Metadata name the seed, termination reason, step size, elapsed
time and RK4 integrator. Limits are 32 seeds, 8–512 steps and a time step from
10⁻⁵ to 1; defaults are one seed, 256 steps and .04. Finite sampling and fixed
steps can miss narrow structures; these are approximate trajectories, without
adaptive-error or invariant certificates.

![Batched 3D vector arrows](images/stage6-vector-field.png)

![Forward RK4 trajectories](images/stage6-streamlines.png)

## Volume ray marching

```python
rho = exp(-2*(x*x+y*y+z*z))
density_scale = viz.colorbar(0, 1, label=r'\rho',
                            colors=('#264b96', '#299bb2', '#f4d35e', '#c94332'))
volume = viz.volume_plot(
    rho, x=(-2, 2), y=(-2, 2), z=(-2, 2), resolution=22,
    mode='mip', color_scale=density_scale, name='Density',
)
# The same API accepts mode='iso', level=.35.
# Supplied volumes use viz.list_volume_plot(data, ...).
```

The WebGL2 path uses Three.js's bundled
[`VolumeRenderShader1`](https://github.com/mrdoob/three.js/blob/r186/examples/jsm/shaders/VolumeShader.js),
with bounded clipping uniforms, a validity mask and the scene color mapping.
`mip` computes a maximum-intensity projection. `iso` shows the first threshold
crossing found by the ray marcher, with its built-in view headlight; the Stage 5
mesh light sources do not control this volume shader. The **Fields & sections**
foldout switches mode and threshold without numerical resampling. Thresholds
default to the middle of the declared color-scale domain; the threshold slider
is enabled in iso mode. Orthographic
and perspective cameras are supported.

World values are sampled/stored in float64 on the CPU. The bounded GPU texture
stores normalized scalar values and a validity channel in 8-bit channels;
thresholds and the declared color scale convert to that data range. MIP opacity
increases linearly across the declared color scale; iso mode uses the specified
object opacity. Rendering masks missing samples and detected guard/branch
boundaries. Native resolution is 2–31, default 20; supplied grids keep their
original dimensions. GPU precision and ray steps can miss thin features or
shift a threshold surface. Ray-march lighting and compositing with intersecting
opaque geometry or multiple volumes are approximate; separate panels are
preferable when those depth relationships matter. Volume projection picking is
not presented as an analytic surface intersection; use a scalar slice to
inspect local values.

![GPU maximum-intensity volume projection](images/stage6-volume-mip-gpu.png)

![GPU ray-marched threshold surface](images/stage6-volume-iso-gpu.png)

During camera motion volumes render at a reduced pixel ratio, restoring settled
quality before raster export. Ray-marched panels cap their canvas at 1.5 million
pixels (pixel ratio at most 1); raster SVG records its actual image dimensions. Camera movement still uses existing geometry and
grid data, with the fast label projection from Stage 5. At most four WebGL
contexts are active per view; the existing context-loss recovery retains the
camera, clipping planes, modes and thresholds.

## Composition, scales and export

```python
left = viz.slice_plot(sin(x)*cos(y)+z/2, color_scale=scale,
                     plane=viz.clip_plane((1, 0, 0), 0, clip=False),
                     show_colorbar=False)
right = viz.slice_plot(sin(x)*cos(y)+z/2, color_scale=scale,
                      show_colorbar=False)
combined = viz.grid([left, right], colorbars=[scale], names=['X slice', 'Z slice'])
```

Use the same `viz.ColorBar` for related fields and the document guide so domain,
colors and label agree. `show_colorbar=False` hides a leaf guide in a document
with a shared colorbar. Up to two distinct leaf scales display side by side;
documents retain their existing four-guide limit. Base colors interpolate in
sRGB and clamp outside the declared scalar domain. Mesh/arrow lighting can
modulate them; scalar slices remain unlit.

All field types compose with existing 3D figures through `overlay`, or with
2D/3D panels through `grid`. An overlay inherits the first figure's lighting and
clipping unless explicitly overridden. Field sampling is in world coordinates;
use supplied mesh geometry for affine transforms of sampled results rather
than applying an undeclared field-domain transform.

![Two scalar slices using one document scale](images/stage6-shared-scales.png)

| Export | Actual representation |
|---|---|
| Vector SVG and Python PDF/PNG | Projected mesh/line geometry and vector math. Volumes become three orthogonal sampled slices, visibly labeled as a **volume preview**. They are not silently substituted for the ray-marched projection. |
| Browser Raster SVG / PNG | The current GPU view, including volume projection, with the existing explicit raster-layer manifest. Raster SVG retains vector labels. |
| HTML / JSON | Native programs or supplied data, clipping planes, slice planes, levels, volume modes, parameters, cameras, visibility and bounded undo/replay. |
| WebGL unavailable or lost | The same labeled volume slice previews, with local controls and projected-vector cameras; restoration returns to the GPU representation. |

Projected-vector output retains the Stage 5 painter-sorting limitations for
intersections, transparency and shading. CPU float64 data, float32 normalized
mesh buffers and 8-bit volume texture precision are named separately. No source
shader, HTML, code, URL or kernel callback can be supplied in a scene.

![Volume and slice in a shared document](images/stage6-volume-comparison-gpu.png)

![Explicit vector volume preview](images/stage6-volume-vector-preview.png)

## Limits and verification

The v5 3D schema is extended with optional field/clipping state; older v5 files
remain readable, and v3 documents retain mixed leaves. The 1 MB specification,
128 nodes, at most two volumes per leaf, 32,768 aggregate source samples/vertices and 65,536 source triangles
remain enforced. Generated field geometry has a separate 32,768-vertex /
65,536-triangle budget; an explicit error asks for lower resolution when it is
exceeded. World geometry and sampled scalar grids use bounded caches. Scene
transforms, field controls and source identities validate before rendering.

The 13-page gallery covers oblique mesh clipping, sections, two implicit
surfaces, arbitrary scalar slices, batched vectors, RK4 streamlines, native MIP
and threshold volumes, supplied volumes, masks, shared scales and volume/slice composition. Analytical
fixtures check sphere radius, exact plane intersections, trilinear values,
mask handling and oscillator-radius error. Browser fixtures check offline
rendering, modes, worker cancellation, clipping without resampling, saved-view
reopening and actual WebGL volume loss/restoration. The detailed record is
[visualization-stage6-acceptance.json](visualization-stage6-acceptance.json).

Acceptance passed **221 Python, 66 runtime and 50 Chromium browser tests**
(337 total), type checking, Python linting, installed-wheel API/browser checks,
asset/license parity, desktop/narrow visual review and Poppler-rendered PDF
review. Fourteen sample images include actual GPU projections, controls and
the explicitly labeled volume vector fallback.

The thumbnail follow-up adds a browser regression that validates all 13 source/image
hashes and compares fresh torus, MIP volume and composed-volume GPU renders
against the gallery PNGs, allowing only minor antialiasing differences. This
check, type checking, example linting and a visual review of all cards passed.
The eight reference PNGs generated by `--images` now use browser captures too.
