# Local interaction

The interaction layer (Stage 4) provides selectors, direct locators, pinned probes, linked row selection,
parameter animation, undo/redo and replay. HTML runs offline without Python,
a kernel, a server, a CDN or a TeX installation. The existing zoom buttons,
wheel/pinch zoom, pan and direct axis ranges remain available. One **Interact**
menu contains the extra controls. A composed document uses one menu for all panels.
Every function named here has a reference page with its options and executed examples: see the [plotting reference](reference/guide-visualization.md).

![A moving Gaussian with a bounded locator](images/stage4-locator-controls.png)

## Bounded controls and locators

```python
from wolfsymb import symbols, exp
from wolfsymb import viz

x, y, a, b, k = symbols('x y a b k')
fig = viz.density(
    exp(-k*((x-a)**2 + (y-b)**2)),
    x=(-3, 3), y=(-3, 3), resolution=48,
    parameters={
        a: viz.slider(-2, 2, value=.5, step=.05),
        b: viz.slider(-2, 2, value=0, step=.05),
        k: viz.selector([.5, 1, 2, 4],
                        labels=['Broad', 'Normal', 'Narrow', 'Sharp'], value=1),
    },
    title=r'e^{-k((x-a)^2+(y-b)^2)}',
).interact(
    locators=[viz.locator(a, b, name='Gaussian centre')],
    probes=[viz.probe(0, 0, name='Origin')],
    animation=viz.animate(a, seconds=5, loop=False),
)
fig.save('gaussian.html')
```

A selector maps human-readable labels to a finite set of real numeric values.
It accepts 2–64 distinct values; the initial value must be a member. It uses
native parameter identity and compiles through the same numeric program as a
slider. Strings, callbacks and executable expressions are not control values.

Drag the green locator, or focus it with Tab and use the arrow keys. Its two
coordinates update two existing, distinct, editable parameters. Values clamp to
the declared bounds and snap to an explicit slider step or nearest selector
choice. Screen positions convert through the current linear, log or symlog
camera. A locator outside the viewport is hidden; View → Reset restores the
camera, while sliders can also bring the handle back into view. A locator
updates a declared parameter assignment, not an equation solver or a constraint.

Shared parameters propagate to every bound panel and to the single document
control. Independent parameters retain their scope. Overlay remaps locator
and animation references together with numeric programs. Conflicting overlay
selection groups or animations fail explicitly; configure a common interaction
on the completed overlay instead. A new composition starts a new document
journal; current panel values and marks remain available.

## Probes and selection

Choose **Interact → Pointer → Pin probe** and click inside the plot. Purple marks
retain data coordinates while the camera changes. Drag a probe to move it;
Tab to it and press Delete/Backspace to remove it. **Clear marks** removes probes
and selected row IDs and can be undone. The menu shows coordinates and locally
recomputed function values. Probes on poles, masked regions or unsupported
branches report undefined/masked values. Values use float64 and are sampled,
not interval enclosures or certified roots.

Probes evaluate analytic curves, scalar/complex fields and vector programs.
For supplied datasets they pin coordinates; point inspection supplies the row
values. No interpolant is silently invented for a dataset.

![The same row identities in two coordinate systems](images/stage4-selected-rows.png)

```python
rows = [(-2, -1), (-1, 1.2), (0, .5), (1, -.5), (2, -1.4)]
ids = [f'row:{i}' for i in range(len(rows))]
a = viz.list_plot(rows, ids=ids).interact(selection_group='measurements')
b = viz.list_plot([(y, x*x) for x, y in rows], ids=ids).interact(
    selection_group='measurements')
viz.grid([a, b], names=['Original', 'Transformed']).save('linked.html')
```

Choose **Select data**. Click a supplied point or drag a rectangular brush;
Shift adds rows. Matching IDs highlight in panels with the same explicit
`selection_group`, even when their coordinates differ. IDs absent from a panel
produce no mark. Hidden layers do not participate. Selection changes view state;
it does not change the source dataset or symbolic expression. A single figure
can select rows without a group; cross-panel linking requires an explicit group.
Generated analytic sample indices, raster pixels and aggregates do not become
row identities. Selection applies to supplied series (scatter, line and related
series modes), with at most 256 IDs / 2 KB per selection. The retained IDs appear
in exported JSON; this bounds work for dense brushes. General semantic selection
for graph/spatial aggregates belongs to the later scaling stages.

## Animation, undo and portable replay

`viz.animate(parameter, seconds=4, loop=True)` declares a bounded parameter sweep.
It starts only when Play is pressed. Pause, Escape and the position scrubber stop
playback; discrete selectors move through valid choices. Playback follows elapsed
time and waits for the previous render before submitting another frame. Heavy
plots may skip intermediate frames. Numeric ranges sweep linearly; the plot's
axis transformation does not change the parameter schedule.

Undo/Redo lives in Interact; Ctrl/Cmd+Z and Shift+Ctrl/Cmd+Z work with plot focus.
Pointer gestures, slider input and animation frames coalesce within 500 ms.
Replay restores journal states at 450 ms intervals and can be stopped. Editing
after Undo discards the abandoned future. Documents restore panel cameras,
parameters, visibility, marks and active panel together. Hover and pointer mode
are transient UI state; they are not replayed. Animation is paused on reopening.

HTML and JSON exports freeze the current assignments, camera, visibility, probes,
selection and bounded `interaction_history`. They reopen with Undo/Redo intact.
The journal has a version, cursor and at most 64 labelled snapshots / 128 KB;
oldest states are evicted. A single state must fit the 120 KB replay budget.
Each panel's marks are limited to 4 KB, 16 probes and 8 locators. Python and the
browser validate imported identities, bounds, discrete values, camera scales,
array budgets and journal structure. Replaying restores data, never source code.

SVG/PNG/PDF export freezes the current view and includes selection rings, probes
and locator handles, with coordinates and interaction declarations in the SVG
manifest. There is no hover bubble or live playback in a static export. Figures
saved from Python have their declared initial values; browser downloads capture
the current local state.

## Workers, cancellation and cache

Every leaf render update runs in a dedicated Blob Web Worker containing the
bundled renderer, restricted numeric interpreter and MathJax SVG typesetter.
There are no worker URLs to fetch and no dynamic `eval`. The HTML CSP permits
Blob workers while keeping `connect-src 'none'`. Sandbox notebook frames retain
`allow-scripts allow-downloads` and do not require same-origin privileges.

Every request has a monotonically increasing ID. A newer request resolves the
superseded request as cancelled; running workers are terminated for hard
cancellation. Changes during worker startup replace the pending request.
Both the request ID and view revision must match before geometry can enter the
DOM. Destroying a figure terminates its worker and revokes its Blob URL.

A per-leaf LRU caches at most 8 render results / 16 MiB estimated UTF-16 JSON
size; results larger than 8 MiB are not cached. Keys include camera, parameters,
visibility, aspect and preview/refined quality; immutable source and render
options belong to that leaf's executor. Marks redraw independently using the
current view. Repeated views and undo can reuse cached numeric geometry.
Workers retain only bounded math glyph caches. Documents have at most 16 panels.

During evaluation the last completed image stays visible and is marked as
updating; control values and history already reflect the new assignment. Hover
is disabled while geometry is pending, to avoid pairing old geometry with new
values. Preview updates settle to the adaptive budget after 120 ms of inactivity.
Errors are shown in the footer/inspector. Workers are required for interactive
rendering; static SVG generation through Node remains available without them.
Initial shared-y fitting in documents and high-quality export still use the
synchronous common renderer. They are separate from interactive worker updates.

**Sampling & source** reports worker requests, cancellations, completions,
cache hits and cache bytes alongside existing numeric diagnostics. The public
`WolfViz.mount(host, spec)` handle exposes `snapshot`, `report`, `setParameter`,
`setMode`, `undo`, `redo` and `destroy` on leaf figures. Document handles provide
shared `setParameter`, `setView`, `snapshot` and `destroy`. Custom host events
include `wolfviz:rendered`, `wolfviz:parameter`, `wolfviz:locator`,
`wolfviz:probe`, `wolfviz:selection` and errors; they contain data, not callbacks
embedded in the portable spec.

![Discrete parameter animation](images/stage4-selector-animation.png)

![A dense field used for worker stress checks](images/stage4-worker-stress.png)

## Examples and acceptance

Generate four offline examples, JSON snapshots, deterministic SVGs and sample
images with:

```sh
python examples/graphics_interaction.py --output gallery --images docs_external/images
```

The examples cover a draggable Gaussian, discrete animation, linked selection
and a dense resampling stress case. Browser coverage checks cancellation and
latest-result fencing, responsiveness, bounded cache reuse, pointer/keyboard
locators, shared controls, probes, atomic document undo and HTML/JSON reopening.
Acceptance passed 158 Python checks, 49 runtime checks and 26 browser checks,
plus type checking and clean installed-wheel/browser smoke checks. The stress
fixture recorded zero stale render events while controls remained responsive.
The exact counts, budgets, runtime hash and measurements are recorded in
`visualization-stage4-acceptance.json`. Six generated sample images are maintained
with this guide.
