# WolfSymb Visual System — Product Strategy & Implementation Plan (v1)

> **A mathematical visualization environment, not merely a plotting library**  
> **Date:** 24 October 2026  
> **Status:** Proposed design and acceptance specification; APIs, schedules and performance figures are targets, not existing functionality.  
> **Project:** WolfSymb (formerly IndexCAS)  
> **Proposed Python namespace:** `wolfsymb.viz`  
> **Working UI name:** **WolfViz** (subsystem name, not a separate brand decision)  
> **Primary client:** Wolfbook's VS Code notebook/webview; also Jupyter, standalone browser, static exported documents.  
> **Interpretation:** The question's “mathplotlyb” is treated as **Matplotlib**, with **Plotly** also analysed because it is an important interactive comparison.

---

## 0. Executive decision

**Do not build a Matplotlib clone or a thin Plotly wrapper.** Build a **symbolic-aware, declarative mathematical visualization layer** in which an expression, its domain, numerical evaluation, geometry, interactive state, source history and mathematical assumptions remain connected.

The central architecture is:

```text
WolfSymb exact expression / tensor graph / proof history / numerical data
                              |
          Symbolic analysis + typed visualization compiler
          domain • singularities • branch choices • units
          evaluator • adaptive sampling • enclosures
                              |
                VisualSpec (portable, versioned)
      scene • layers • transforms • semantic links • controls
                              |
       +----------------------+----------------------+
       |                      |                      |
 Web renderer          Export renderer        Adapter renderers
 SVG + Canvas          SVG/PDF/PNG            Matplotlib/Plotly
 3D WebGL/Three        vector-first           optional bridges
       |                      |                      |
 Wolfbook / Jupyter    papers / LaTeX       compatibility / reuse
       |
  visual gestures -> typed events -> WolfSymb expressions and jobs
```

**Highest-value differentiators** (in order):

1. **Semantic plots:** every visible feature links to the generating symbolic expression and mathematical assumptions.
2. **Trust-aware plotting:** show domain holes, suspected poles, branch cuts, underresolved regions, numerical precision and rigorous bounds where actually available.
3. **Live symbolic manipulation:** change a parameter, select a plot segment, inspect its derivative, solve an equation or highlight the underlying AST/proof step.
4. **Complex-analysis laboratory:** phase portraits, zeros/poles/cuts, continuation paths and sheet switching; especially useful for HPL/GPL and QSC applications.
5. **Algebra as a picture:** inspect tensor-contraction networks, indexed tensor symmetries, expression DAGs, rewrite matches and derivation histories.
6. **Research-quality export from the same specification:** reproducible SVG/PDF with LaTeX mathematics, alongside an interactive self-contained HTML artifact.

**Product principle:** The image must not pretend to prove mathematics. A plotted sample is evidence, not an identity proof. Formal claims remain the responsibility of WolfSymb's existing proof/verification infrastructure.

**Integration assumption:** WolfSymb's implementation has advanced, but its current repository and concrete API were not inspected for this revision. Week 0 includes a short audit to adapt these module boundaries to the actual code. Do not rewrite working functionality to satisfy an aspirational diagram.

---

## 1. Competitive analysis: what to learn, preserve and improve

### 1.1 Decision matrix (qualitative, not a benchmark)

| System | What is genuinely good | Where it is weaker *for WolfSymb's intended research workflow* | What to borrow |
|---|---|---|---|
| **Mathematica / Wolfram Language** | One-line symbolic `Plot`, `ContourPlot`, `ComplexPlot`, `Graphics3D`; integrated numerical algorithms; expressive styling and mathematical typesetting; `Manipulate`/`Dynamic` and locators; smooth path from computation to demonstration. | Complex option system and evaluation semantics; dependencies across `Dynamic`, `TrackedSymbols`, evaluation and front-end can be tricky; interactive updates may require expensive kernel evaluation; numerical sampling/precision decisions are less exposed than an auditable research workflow needs; 3D publication exports may rasterize. | Symbolic-first API; mathematical defaults; controls and direct manipulation; high-level geometric primitives. |
| **Matplotlib** | Extremely mature 2D, figure/axes/artist abstraction, fine control of ticks, legends and layout, wide scientific compatibility, excellent publication workflows, many GUI and raster/vector backends. | `pyplot` implicit state can complicate reproducibility; sophisticated real-time interaction requires event-loop or widget plumbing; `mplot3d` is fundamentally projected 3D rather than a full scientific 3D pipeline; little native symbolic-domain/proof awareness. | Explicit figure axes model; publication standards; styling and export precision; plotting fixtures/tests. |
| **Plotly / Plotly.js** | Web-native interactions, portable figure schema, hover/selection/pan/zoom, accessible HTML export, 3D plots and notebooks; good declarative data-centric figures. | Does not understand mathematical assumptions or analytic domains; complex symbolic expressions must be pre-evaluated; WebGL traces may rasterize in SVG/PDF; many large WebGL figures hit context limits; reproducible image export currently depends on Kaleido/Chrome. | JSON specification, web interaction, hover events, linkable views, HTML sharing, interoperability. |
| **Makie.jl** | Common plotting API with GL, Cairo and web backends; interactive 2D/3D; reactive `Observables`, controllable scene graphs and differentiated publication path. | Julia integration is natural; native WolfSymb C++/Python and VS Code webview integration would need a cross-language bridge; subtle backend differences need testing. | Separate common scene semantics from rendering backends; observable dependency graph. |
| **HoloViews / Datashader** | High-level data views and backend choices; aggregate massive datasets in screen space; supports progressive drill-down when a live computation process is present. | Aggregation may obscure individual points; re-rendering on zoom often needs a live backend; not an exact-mathematics engine. | Viewport-driven tiling, aggregation, level-of-detail and progressive updates. |
| **PyVista / VTK / vtk.js** | Strong scientific 3D, mesh filters, slicing/clipping, volumes, engineering workflows, high-quality tested 3D pipeline. | Heavier integration stack; general mesh representation lacks intrinsic WolfSymb algebraic proof semantics. | Specialized 3D algorithms and import/export; do **not** reimplement full VTK. |
| **Vega-Lite / Observable Plot** | Concise declarative grammar, composition and reproducible statistical graphics. | Not designed to interpret implicit algebraic varieties, tensor identities or branch conventions. | Typed declarative layers, composition and predictable mappings. |

**Important fairness:** Mathematica already has adaptive sampling and exclusions, rich complex plots, highly capable interaction and PDF export; Matplotlib has interactive event APIs; Plotly can create static vectors for many trace types. WolfSymb's opportunity is **not** to claim these capabilities are absent. Its opportunity is to integrate them with transparent algebraic semantics, rigorous optional validation, reproducible agents and rich research-specific plots. Sources: [W01–W12].

### 1.2 Mathematica: specific features worth copying

- Function-first experience: `Plot[Sin[x], {x,0,10}]` maps directly to mathematical notation and does not force users to build a dataframe.
- `Manipulate`, `Dynamic`, `Locator` and controllable reevaluation are genuinely strong. Reproduce their convenience, but replace implicit dependency discovery with explicit, inspectable bindings.
- Symbolic processing before numerical evaluation is often valuable: detect special points, roots, asymptotes and symmetries when inexpensive.
- `ComplexPlot` already has meaningful domain-colouring schemes for zeros/poles; WolfSymb should go further with interactive contours, cuts, path continuation and provenance.
- `PlotPoints`/`MaxRecursion` and `Exclusions` are valuable controls; improve them by exposing sampling diagnostics and boundedness reports.
- Publishable styling and PDF export are essential. Reproducible layout should be a first-class artifact, not only a screenshot.

### 1.3 Mathematica: concrete pain points to improve

1. **Opaque trade-offs:** for each sampled plot, show `evaluations`, `subdivisions`, `max_estimated_error`, `uncertain_intervals`, precision, and exclusions.
2. **Cross-layer state:** a bound control specifies which symbolic parameter it affects, how updates propagate, whether recomputation is local or kernel-side, and the caching key.
3. **Discontinuous interaction cost:** let a slider show a cheap, responsive preview, then refine asynchronously when released; do not force expensive exact evaluation on every mouse event.
4. **Data-to-paper transition:** publication export is prepared from a stable figure spec, with predictable labels and layout even when browser/GPU rendering is used interactively.
5. **Unclear mathematical provenance:** clicking any mathematically generated curve or surface should explain the function, domain, assumptions and evaluation method.
6. **Hidden exceptional sets:** holes, poles and branch cuts are geometrical/analytic objects—not merely discontinuities smoothed away by more sampling.

These are *product-design targets*, not claims that Mathematica invariably gets them wrong.

### 1.4 Matplotlib: what to keep and what to avoid

**Keep**: `Figure`/`Axes` composition, styles, direct control of scales and ticks, insets, subplots, confidence intervals, publication PDF/SVG.

**Avoid**: relying on module-global “current figure” as the canonical API; requiring GUI event-loop knowledge for symbolic sliders; expecting users to manually sample functions they have already declared symbolically.

`FigureSpec` is immutable; `figure = plot(...).style(...)` returns a new spec. Mutable UIs may maintain a separate, explicitly versioned **view state**.

### 1.5 Plotly: what to keep and what to avoid

**Keep**: browser interactions, hover inspect, figure-schema approach, linked brushing, exportable interactive HTML, good initial plotting speed.

**Avoid**: sending an entire million-point trace for every viewport; treating every 3D graphic as a static mesh disconnected from its formula; relying on one renderer for both fully interactive high-density plots and clean vector export. Plotly itself documents its WebGL vector-export/context constraints [W07].

---

## 2. Product definition and personas

| User | Main job | Required visual experience |
|---|---|---|
| Mathematical physicist | Explore exact functions, tensors, singularities, branches and noncommutative simplifications. | Complex plots, branch/path inspector, tensor/proof views, arbitrary precision and trust labels. |
| Mathematician | Explore varieties, implicit curves, parameter-dependent systems. | Adaptive mathematical plots, exact-domain overlays, root/critical-point annotations, topology-aware optional modes. |
| Numerical researcher | Examine simulations and huge datasets, test numerical solvers. | Fast dense data, multi-scale plots, slice/isosurface views, streaming and precision metadata. |
| Lecturer/student | Experiment quickly with parameters and share a complete figure. | One-line syntax, high-quality defaults, manipulators, snapshots and self-contained HTML. |
| Coding/research agent | Produce, inspect, debug and export mathematics using tools. | Structured figure schema, `describe`, plot diagnostics, zoomed region retrieval, provenance and machine-readable events. |

**North-star workflow:** Type an indexed or analytic expression; obtain a useful plot immediately; interact; click a suspicious feature; inspect the corresponding mathematical subexpression; request exact analysis; export a scientifically credible figure and replayable derivation.

---

## 3. Twelve USPs ranked by importance

| # | USP | Concrete capability | Differentiation | Release |
|---|---|---|---|---|
| 1 | **Symbolic-to-visual linkage** | Click a curve/region and retrieve exact expression, factors, parameters, assumptions and provenance. | A native CAS capability rather than numerical metadata in a plot. | V1 |
| 2 | **Plot diagnostics and honesty** | Inspect sampling grid, unresolved intervals, precision, domain holes and warnings. | Transparency absent from most basic plotting workflows. | V1 |
| 3 | **Live mathematical controls** | Parameter sliders, selection, sensitivity, derivatives, extrema; incremental recompute. | Mathematica-like ease with explicit dependency graph. | V1 |
| 4 | **One spec, web + paper** | Interactive 2D/3D and deterministic SVG/PDF/PNG from one figure description. | Avoid web-only and paper-only lock-in. | V1–V2 |
| 5 | **Complex-function workbench** | Domain colouring, `|f|`/argument, zeros/poles, branch cuts and contour paths. | Strong fit to QSC, HPL and analytic continuation. | V2 |
| 6 | **Tensor network visualiser** | Port graph of contractions; free/dummy indices, spaces, signed permutations, selectable factors. | First-class indexed-algebra visual tooling. | V2 |
| 7 | **Proof/rewrite visual debugging** | Show expression DAG, rule match, changed subgraph, intermediate costs, proof certificate. | Deep link to transformation language and agents. | V2 |
| 8 | **Math-aware automatic annotation** | Display verified/suspected zeros, poles, extrema, excluded points with trust markers. | More reliable than ordinary plotting heuristics. | V2 |
| 9 | **Interactive source editing** | Dragged root/point/parameter maps to a typed constraint or symbolic parameter update. | A visual front end to mathematical manipulation. | V2–V3 |
| 10 | **Topology-aware implicit geometry** | Optional interval/subdivision-based curve and surface isolation; unresolved regions visible. | Stronger claims than purely sampled meshing, when supported. | V3 |
| 11 | **Large-data semantic zoom** | Multi-resolution aggregation and lazy recomputation with analytic provenance. | Combine Datashader scale with CAS semantics. | V2 |
| 12 | **Agent-readable visuals** | `inspect`, `explain_feature`, `compare_figures`, exported recipes and structured warnings. | Makes plots useful for AI research workflows without vision-only guessing. | V2 |

**Launch focus:** USPs 1–4 with one showcase for #5 and one for #6. Do not attempt all 12 simultaneously.

---

## 4. Five flagship demonstrations

Each demo must be end-to-end: native expression -> figure spec -> live interaction -> diagnostics -> export -> tests.

### F1 — Mathematical holes, poles and honest sampling

Plot `f(x)=(x²−1)/(x−1)` on `[−3,3]` in an **analytic** context. Mark the excluded point `x=1` as a hole even though formal rational cancellation produces `x+1`. Compare with `f(x)=1/(x−1)` (pole) and `sin(1/x)` (unbounded oscillation in frequency near zero).

The plot must report how each feature was derived: exact rational analysis, interval enclosure, or only sampled evidence. Never draw across a known excluded point without marking it.

### F2 — Live symbolic parameter and numerical sensitivity

Explore `f(x;a,b)=sin(a*x)/(1+b*x²)` with two sliders. Live preview updates rapidly, then high-quality refinement on release. Click an extremum to request `solve(diff(f,x)==0, x)` or a numerical root analysis. The source expression stays linked to the point.

### F3 — Complex function and branch-cut laboratory

Display `log(z)`, `sqrt(z)` and later HPL/GPL/QSC functions as phase portrait + `log|f|` + selected value along a path. The branch choice is an **explicit mathematical parameter**. Clicking a path reveals crossing of declared cuts; continuation between sheets is not inferred from a colour palette.

### F4 — Tensor network and rewrite inspector

Render a contraction graph `A[a,-b] * B[b,-c] * C[c]`, highlighting free vs contracted index ports, index spaces, factor symmetries and the exact subexpression represented by a selected graph node. Animate a signed slot permutation or a Bianchi reduction, showing before/after and certificate reference.

### F5 — Research-quality export and reproducibility

Take an interactive figure (with math labels, 2D curves, 3D inset or a second viewport) and export: (a) semantic JSON, (b) SVG/PDF for 2D vector data and true text/math glyphs where supported, (c) high-resolution PNG, (d) self-contained interactive HTML, and (e) replayable Python.

Print figure size, fonts, backend, sampling settings, expression/context hashes and any rasterized layers in an export manifest. A GPU-generated 3D surface may be rasterized in a PDF; call that out explicitly.

---

## 5. Design principles — normative

1. **Mathematics before pixels.** Expressions, domains, assumptions, symmetries and branch conventions are inputs to plotting.
2. **A figure is a value.** `FigureSpec` is immutable and serializable. View state (`camera`, `hover`, `selection`, `sliders`) is separate.
3. **No implicit global figure.** All changes target a figure/layer explicitly; no hidden `gcf()`-like singleton is required.
4. **Scientific claims are typed.** `sampled` is not `interval_enclosed`, which is not `topology_certified`, which is not `symbolic_proof`.
5. **Use proven external renderers.** Do not implement arbitrary 3D meshes, codecs, typography and rasterization from scratch.
6. **Progressive by default.** Fast preview, cancellable refinement, viewport-specific jobs and content-hash caches.
7. **One exact symbolic source, multiple numeric representations.** Floats for drawing are allowed; the evaluation contract records precision and error.
8. **Research reproducibility.** VisualSpec + expression/context hashes + data sources + renderer versions, with offline snapshots where required.
9. **Safe in notebooks and webviews.** No arbitrary script execution from untrusted figure data.
10. **Accessible and visually clear.** Color-safe defaults, keyboard navigation, meaningful alt summaries, printable design themes and legible math labels.

---

## 6. Architecture and API boundaries

### 6.1 Modules

```text
wolfsymb/
  viz/
    api.py                 # plot, explore, implicit, phase, tensor_graph ...
    spec.py                # FigureSpec, LayerSpec, source/interaction types
    styles.py              # paper, talk, dark, research defaults
    inspect.py             # plot diagnostics and feature inspection
    export.py              # svg/pdf/png/html/spec

cpp/viz/
  analysis/                # domain, singularity, assumptions, expression handles
  evaluate/                # compiled numeric evaluator and arbitrary-precision adapter
  sampling/                # adaptive 1D, contours, mesh generation
  precision/               # FLINT/Arb enclosures where supported
  geometry/                # derived graphical primitives + provenance links
  protocol/                # validated versioned VisualSpec and binary tile encoding

frontend/wolfviz/
  core/                    # validated types + scene/diff application
  rendering/               # SVG, Canvas, Three.js, WebGL2, later WebGPU
  math-text/               # KaTeX/MathJax, glyph/layout measurement
  interactions/            # zoom/pan/inspect/selection/parameter controls
  panes/                   # diagnostic drawer, expression inspector, proof view
  export/                  # browser export, offline HTML packaging
  clients/                 # Wolfbook adapter, Jupyter adapter, standalone

adapters/
  matplotlib/              # optional publication/data-plot conversion
  plotly/                  # optional interop, not foundational
  pyvista/                 # optional heavy 3D scientific data bridge
```

#### Ownership rule

- **WolfSymb kernel owns:** mathematical meaning, indices, domain guards, branch conventions, evaluation and certificates.
- **Visual compiler owns:** sampling, meshing requests, visual layers, summary diagnostics, geometry provenance.
- **Renderer owns:** projection, axes layout, hit testing, text placement, cameras, GPU buffers, drawing.
- **Host (Wolfbook/Jupyter) owns:** notebook lifecycle, source edits, filesystem permissions, user session.

Rendering must not silently change mathematical expressions. Browser shader execution only receives a whitelisted, validated numeric intermediate program, never arbitrary user-provided Python/C++/JavaScript.

### 6.2 VisualSpec as the contract

The native object is a **typed `FigureSpec`** which stores *what the mathematical visualization is*, not just the latest vertex buffer.

```python
@dataclass(frozen=True)
class FigureSpec:
    schema_version: str
    figure_id: str
    views: tuple[ViewSpec, ...]
    layers: tuple[LayerSpec, ...]
    sources: tuple[SourceSpec, ...]      # expression and data handles
    controls: tuple[ControlSpec, ...]
    interactions: tuple[InteractionSpec, ...]
    style: StyleSpec
    provenance: ProvenanceSpec
```

**Stable identifiers** link plotted segments/vertices/features to the generating expression handles and parameter choices. A layer's renderer geometry is a *derived artifact* that can be invalidated independently.

### 6.3 JSON envelope example

```json
{
  "schema": "wolfsymb.visual/1",
  "figure_id": "fig:sha256-...",
  "sources": [{
    "id": "src:f",
    "kind": "symbolic_expression",
    "expression_handle": "expr:...",
    "context_handle": "ctx:...",
    "variables": ["x"],
    "domain": {"x": [-3, 3]},
    "analytic_mode": true
  }],
  "views": [{"id": "main", "dimension": 2, "coordinates": "cartesian"}],
  "layers": [{
    "id": "curve",
    "type": "function_curve",
    "source": "src:f",
    "view": "main",
    "quality": "preview_then_refine",
    "samples_handle": "tile:...",
    "feature_index_handle": "features:..."
  }],
  "controls": [],
  "style": {"theme": "paper", "math_labels": true},
  "provenance": {"sampling_algorithm": "adaptive1d-v1", "precision_bits": 128}
}
```

Binary arrays are separate length-validated blobs (Arrow/typed arrays/CBOR as appropriate); never embed millions of numeric values in JSON. Document byte order, shape, dtype, compression, missing-value semantics and maximum size.

### 6.4 Three levels of interactivity

1. **Local, zero-kernel:** pan/zoom/rotate/hover over existing geometry, legend toggles, style and camera changes.
2. **Fast numeric:** parameter updates with precompiled safe evaluators and GPU/CPU resampling for supported elementary expressions.
3. **Kernel job:** symbolic parameter specialisation, arbitrary-precision HPL/QSC evaluation, branch tracking, exact roots, certified meshing and long dataset queries.

A view declares its level and latency expectations. A UI never stalls simply because a kernel operation is expensive.

### 6.5 Integrate with the existing WolfSymb job/agent system

Long sampling and exact analysis use the existing job handles, budgets, progress events and caching (rather than a second, incompatible async framework). Visualization operations publish:

- `figure.preview_ready`
- `figure.refinement_started`
- `figure.tile_ready`
- `figure.feature_selected`
- `figure.quality_warning`
- `figure.refinement_finished`
- `figure.export_ready`

Each event carries `figure_id`, `source_version`, `viewport_revision`, `job_id`, `sequence`, `timestamp`, `quality` and optionally `certificate_handle`. Ignore late results for obsolete view revisions; support cancellation and cache reuse.

---

## 7. Math-aware numeric plotting algorithms

### 7.1 Scalar functions: a deliberately layered approach

**Pass A — exact pre-analysis (when cheap)**

- Classify as rational, algebraic, elementary transcendental, special-function or opaque callback.
- Extract real domain guards, known isolated poles, removable singularities and branch points from the *original analytic expression* and explicit assumptions.
- Use factorization and exact polynomial root isolation only when appropriate; never silently change the analytic domain by cancellation.
- Mark `known`, `suspected` and `unknown` features separately.

**Pass B — fast preview**

- Sample a moderate initial grid, respecting declared exclusions.
- Subdivide segments using variation, curvature, finite differences or error heuristics.
- Avoid drawing bridges across known excluded points.
- Produce geometry plus a coverage/diagnostic summary.

**Pass C — deeper refinement**

- Refine in *screen space* based on viewport, zoom and curve speed/curvature.
- Reevaluate near suspected exceptional points with higher precision where available.
- Optionally use interval arithmetic to bound `f` and `f'` over subintervals; report unresolved regions rather than claiming complete coverage.

**Pass D — export refinement**

- Independent target for 300–600 DPI or vector line quality; reproducible sampling budget and algorithm.

### 7.2 Important failure cases

| Function | Naive failure | Required behaviour |
|---|---|---|
| `(x*x-1)/(x-1)` | Plots continuous line through hole at `x=1`. | Original analytic domain retained; show hole. |
| `1/(x-1)` | Joins branches through vertical asymptote. | Break geometry; pole label when established. |
| `tan(x)` near `pi/2` | Huge misleading connecting line. | Break and warn if unresolved. |
| `sin(1/x)` around `x=0` | Aliasing masquerades as smoothness. | Undersampling warning / uncertain interval; no unjustified completeness claim. |
| `abs(x)` | Misses cusp. | Detect nonsmooth point if cheaply possible; otherwise sampled warning. |
| `(x**2+y**2-1)**2 == 0` | Uniform sign defeats naive contour sign-change test. | Critical-set/interval/topology-aware mode required to resolve; never claim no contour from sign tests alone. |
| `log(z)` | Branch chosen implicitly and changed silently. | Branch/cut documented in context and plot UI. |
| high-frequency functions | Float aliasing and cancellation. | Expose requested precision and unresolved regions. |

### 7.3 Modes and trustworthy labels

| Mode | Guarantee | Recommended use |
|---|---|---|
| `preview` | Fast heuristically sampled image only. | Interaction and exploration. |
| `adaptive` | Subdivision and diagnostic refinement; **not a proof** of topology or absence of poles. | Default research viewing. |
| `enclosed` | Rigorous value/derivative enclosures **for supported operations and covered cells**; may leave unknown cells. | Confidence in numerical bounds. |
| `topology_checked` | Exact/interval isolation certificate for supported implicit classes and regularity assumptions. | Research figures demanding topological guarantees. |

Never map `enclosed` onto WolfSymb's `certified` symbolic-identity status. A mathematically correct interval bound for sampled cells is **not** a proof of a global functional identity.

**Backend:** FLINT includes the Arb ball-arithmetic facility. An Arb result is an enclosure and may be wide; high precision alone does not imply tight bounds [W13].

### 7.4 Implicit curves and surfaces

- Fast `contour/isosurface`: adaptive marching squares/cubes or an established mesh library, with explicit `approximate` status.
- Robust polygon topology: retain nodal singularities, critical points and connected-component uncertainty, rather than silently smoothing them.
- Rigorous optional approach: adaptive interval subdivision and certified isolation, inspired by Plantinga–Vegter isotopic approximation [W14].
- Detect a special difficulty: non-regular or multiply vanishing level sets. Treat them separately from regular implicit manifolds and return `unsupported_or_unresolved` when a guarantee cannot be established.

### 7.5 Large numeric data

- Pre-aggregate points into view-dependent tiles, preserving scale and aggregation metadata.
- For dense point clouds, use Datashader-style raster aggregation rather than a browser element per sample.
- At deep zoom, request finer tiles or exact points from the backend.
- `hover` on aggregated areas must describe aggregates; do not invent a particular original point as the representative of a tile.
- Report dropped points, subsampling decisions and tiling errors.

### 7.6 Fast compiled evaluators

- Reuse WolfSymb's symbolic simplification/common-subexpression elimination and compile safe numeric subsets to C++/WASM or a restricted GPU evaluator.
- Stage by degree of support: first polynomials/rationals/trig/exponentials, then special functions, then analytic continuation.
- Cache by expression hash, context, parameter set, precision, branch mode and compiler version.
- Numeric evaluation must be cancellation-aware; identify cases requiring arbitrary precision.
- Any client-side evaluator is a **performance engine**, not a trusted theorem prover.

---

## 8. Complex analysis, branch cuts and QSC/HPL applications

This should be WolfSymb's most distinctive *mathematical* visualization domain, after core 2D plots work.

### 8.1 Basic complex view

- Domain colouring (`arg f(z)`, `log|f(z)|`) with documented colour mappings and phase contours.
- Show zeros/poles as markers, each with status `verified`, `numerically_candidate` or `unresolved`; calculate winding numbers numerically with uncertainty tracking.
- Choose and display a branch/cut policy for `log`, `sqrt`, special functions.
- Overlay complex contour paths with draggable endpoints and a live plot of function values along the path.
- Linked panels: phase portrait, modulus heatmap, real/imaginary line slices and pole/zero table.

### 8.2 Research-specific extensions

- **HPL/GPL viewer:** alphabet, integration path, regularisation conventions and cut-crossing reports; do not imply the HPL numeric evaluator already exists.
- **QSC exploration:** P- and Q-functions and their zeros, cuts, Riemann-sheet transitions, spectral parameters and precision profiles; benchmark on a small verified model before promoting as standard functionality.
- **Finite-gap geometry:** spectral curve, sheet navigation and period cycles for supported algebraic examples.
- **MZV diagnostics:** basis coefficients, numerical residuals and PSLQ relation search history are visual data; never label a PSLQ relation as proven without exact reduction.
- **Integrable kernels:** complex poles, zeros of Fredholm approximants, asymptotic matching and parameter-dependent analytic structure.

### 8.3 Branch sheets as first-class objects

A figure must carry `function_context`, `branch`, `base_point`, `continuation_path`, `precision` and `cut_set` as relevant. Sheet switching invokes an explicit mathematical operation; an attractive 3D surface without a declared branch is merely an illustration.

### 8.4 Examples

```python
from wolfsymb import symbol
from wolfsymb.viz import complex_plot, explore, Path

z = symbol("z")
fig = complex_plot(
    log(z), z=(-3-3j, 3+3j),
    layers=("phase", "logmod", "cuts", "critical_points"),
    branch="principal", quality="adaptive",
)
fig.show()

# Proposed API: branch changes are explicit, and expensive steps run as jobs.
fig2 = fig.with_branch("continued", path=Path([...]))
```

---

## 9. Algebra, tensor networks and proof visualization

### 9.1 Tensor networks

Convert an indexed monomial to a **typed port graph**:

- Tensor factor -> labelled node (with parity and head/slot symmetry).
- Tensor slot -> ordered port, with space, variance and position.
- Contracted index -> edge joining ports (not merely a shared printed name).
- Free index -> external leg carrying original label and variance.
- Hyperedges or nested dependency structures -> supported by the graph model where applicable.
- Symmetry group -> interactive slot permutations, with visible signs and stabilisers.

**Critical rule:** the UI graph must preserve enough slot and binder information for a lossless round-trip to a mathematical expression. A generic unlabeled `networkx` diagram is not enough.

**Interactive actions:** select factor/subnetwork; highlight bound indices; inspect scalar coefficient; request `canonicalize_indices` or `tensor_reduce`; animate the transformation (with certificate/reference) and compare before/after network topology.

### 9.2 Expression DAG and derivation views

- Allow large expressions to collapse into shared subexpressions (hash-consed DAG), with degree/size indicators.
- Show `before -> after` transformations using structural and alpha-aware diffs.
- Colour changed subtrees, factor order and graded signs; represent uncertain/unverified steps distinctly.
- Switch between `expression`, `contraction graph`, `rewrite-history` and `proof-certificate` views.
- In a graph, node selection should map to an exact source expression handle + internal path (not a fragile text offset alone).

### 9.3 Visual strategy debugger

For each WolfSymb transformation rule:

```text
Rule:   CliffordAnticommute
Matched site:  ordered-word[2:4]
Context: dimension D, signature mostly-plus, grade even
Input cost: 28       Output cost: 35
Reason: exposes contraction gamma[a] * gamma[-a]
Certificate: cert:...
Chosen by:  Strategy.pipeline(...), goal=Form.clifford_normal()
```

Plot the strategy path as a timeline of expression size, term count, proof status and elapsed time. A transient increase in complexity is meaningful (neural-guided simplification), not automatically a bug.

### 9.4 ProofGarden and neural simplification visualisation (optional, high-value)

WolfSymb's separate **ProofGarden** training-data system already treats equivalent expressions as a graph of verified rewrite actions. A dedicated view should reuse the same immutable IDs and trust semantics, rather than create an unrelated "AI explainer".

- **Nodes:** expression hashes, term counts, DAG size, current mathematical goal and verified normal-form status.
- **Edges:** applied transformation rule, exact matched subgraph, certificate, cost and search-work estimate.
- **Overlays:** deterministic beam search versus neural policy recommendations, candidate-action scores and the best *known* continuation in the explored graph.
- **Interactions:** click node to inspect its formula/tensor graph; scrub path; compare two proposed next steps; export a reproducible strategy trace.
- **Honesty:** neural policy scores indicate heuristic search preference, **not** probability that an identity is true. A partially explored equivalence graph must not be represented as exhaustive.

This feature can distinguish WolfSymb visually from both Mathematica and ordinary plotting tools and is also a practical debugging/training dashboard for the independent neural-module agent. Prioritise after the proof-step viewer is stable (V2/V3), not before the 2D plotting release.

### 9.5 Visual proof limitations

The fact that two graph diagrams look isomorphic does not prove equality when tensor signs, multi-term identities or noncommutative operator ordering matter. The UI *displays* WolfSymb proof results; only the trusted checker validates certificates.

---

## 10. Interactive user experience

### 10.1 Notebook layout

In Wolfbook, the initial experience should be a rich output cell with an optional inspector drawer—not an entire second application.

```text
┌──────────────────────── Wolfbook output ────────────────────────┐
│ f(x;a) = ...                      [2D][complex][3D] [Export]    │
├────────────────────────────────────────────────────────────────┤
│                                                                │
│                          LIVE FIGURE                           │
│         pan / zoom / select / measure / draw contour           │
│                                                                │
├────────────────────────┬───────────────────────────────────────┤
│ a   ─────●─────  1.2   │ Domain: real except x=1               │
│ quality: adaptive      │ Precision: 128 bits                   │
│ [refine] [snapshot]    │ 2 unresolved intervals                 │
└────────────────────────┴───────────────────────────────────────┘
```

The inspector drawer can be collapsed. All diagnostics are accessible but do not overwhelm a simple `plot(sin(x))`.

### 10.2 Direct manipulation contract

- Clicking a point creates a *selection* (view state), not a mathematical assignment.
- “Solve at this point” creates an explicit request whose result can be verified and added to the figure as a new layer.
- Dragging a parameter control produces a typed, bounded update (with units and assumptions checked).
- Draggable branch paths/implicit constraints must be visibly distinguished from the curve whose mathematics they constrain.
- Every edit has an undo/replay record; graphical changes can be converted to reproducible code.

### 10.3 Progressive quality model

1. Slider moves -> reproject or cheap preview with stale-but-labelled data, if needed.
2. Parameter stops -> cancel superseded sampling job; run updated viewport refinement.
3. Results arrive -> progressively replace tiles/segments, without visual flashes or camera reset.
4. On export -> run a separate high-quality sampling/export job and freeze versioned input state.

### 10.4 Figure composition and aesthetics

Ship a small number of excellent themes:

- `paper`: black/white-friendly, publication ticks, modest line widths, compatible with LaTeX.
- `talk`: larger labels, stronger contrast, presentation-friendly 16:9 option.
- `explore`: visible selection, hover, diagnostics and controls.
- `dark`: comfortable interactive research theme (never default for paper output).

Consistency: mathematical superscripts/subscripts, robust multi-line labels, units, scales, legends, linked colour-bars, vector tick labels, real and complex coordinates, accessible high-contrast markers beyond colour.

---

## 11. Rendering strategy and build-vs-buy

### 11.1 Default renderer stack

| Capability | Recommended implementation | Why |
|---|---|---|
| 2D axes, labels, vector lines, lightweight annotations | SVG with d3-scale/axis/zoom primitives | Crisp text, inspectability and easy export. |
| Dense 2D point clouds/rasters | Canvas2D first; optional WebGL tiled renderer | Small MVP, then GPU scale without SVG node explosion. |
| 3D surfaces/networks/meshes | Three.js / WebGL2 baseline | Mature camera, lighting, mesh and picking ecosystem. |
| Advanced 3D compute/render | Three.js WebGPU backend **optional** | Native Metal-backed potential on supported Macs, with fallback; experimental features require testing. |
| Heavy scientific mesh/volume | vtk.js / PyVista adapter, not core rewrite | Cutting, slicing, volumes and established mesh formats. |
| Publication 2D | Direct SVG export + headless PDF conversion; Matplotlib interop optional | True vector data/text and controlled layout; measure export parity. |
| Maths text | KaTeX or MathJax as a display layer; safe HTML/SVG path | Notebook-quality typesetting; never execute embedded scripts. |
| Layout of DAG/tensor networks | ELK.js or Graphviz as optional algorithms, with deterministic seeds/layout constraints | Mature routing/graph algorithms. |
| Statistical/tabular charts | Optional Vega-Lite or Plotly adapter | Reuse instead of cloning established grammars. |

**Do not take a hard dependency on Plotly, a full Python GUI toolkit, a running browser server or a Wolfram kernel for basic 2D plotting.**

### 11.2 Rendering parity

A single `FigureSpec` can render differently (vector paths vs GPU triangles), but the axis ranges, numerical data, special-feature annotations and layout must be semantically identical.

`export()` records any rasterized layer (especially WebGL/WebGPU and complex 3D). If vector fidelity is mandatory and not attainable, report a precise warning or fail rather than silently returning a low-resolution figure.

### 11.3 Data transfer and memory

- Separate spec/control plane (JSON/CBOR) from binary geometry/data plane.
- Stream only changed layer/tile data and reuse GPU buffers across updates.
- Use one or a small pool of GPU contexts per notebook/view, not one context per trace or output cell.
- Suspend offscreen plots; discard/recover GPU allocations after WebGL context loss.
- Stable layer IDs allow cheap view update patches without regenerating whole figures.

### 11.4 Licensing and packaging

- Prefer MIT/BSD/Apache-friendly front-end components compatible with WolfSymb's chosen distribution model; pin package versions and generate an SBOM.
- Pay attention to runtime fonts, LaTeX math rendering and Chrome/headless export deployment, not just JavaScript package licences.
- Treat optional LGPL/GPL scientific executables via explicit dependencies/process boundaries following WolfSymb's existing licensing policy.
- Confirm every dependency's exact pinned-version licence before bundling.

---
## 12. Proposed public API: simple first, expressive when needed

All examples below are **target syntax**, not demonstrations of existing WolfSymb functionality. Keep the API agnostic to plotting backends.

### 12.1 The one-line experience

```python
from wolfsymb import symbols, sin, cos, exp, pi
from wolfsymb import viz

x, a = symbols("x a")

viz.plot(sin(x) / x, x=(-12, 12)).show()
viz.plot([sin(x), cos(x)], x=(-8, 8), theme="paper").show()
viz.parametric((cos(x), sin(x)), x=(0, 2*pi)).show()
```

On a normal desktop, these must work without the user selecting a renderer, manually building NumPy arrays or starting a web server.

### 12.2 User-controlled mathematical correctness

```python
# Target semantics: the analytic-domain context preserves excluded points.
ctx = context(function_domain="analytic", precision_bits=128)
f = (x*x - 1) / (x - 1)

fig = viz.plot(f, x=(-3, 3), context=ctx,
               quality="adaptive", show_exclusions=True)

fig.diagnostics()        # sample count, holes, warnings, precision
fig.explain_feature("hole:1")
fig.with_quality("enclosed", budget=budget(seconds=10))
```

**Caveat:** if an expression was constructed in a context that has already cancelled a rational factor **and discarded analytic-domain restrictions**, the visualization layer cannot magically recover the hole. The kernel must retain exclusions in expression/domain provenance or the user must explicitly supply a domain guard. This is an integration acceptance test.

### 12.3 Interactive parameters

```python
fig = viz.explore(
    exp(-a*x*x) * cos(3*x), x=(-5, 5),
    parameters={a: viz.slider(0.1, 3.0, value=0.8)},
    quality="preview_then_refine",
)
fig.show()
fig.snapshot()            # immutable figure + parameter state
```

Bindings refer to **declared WolfSymb symbols**, not string matching or a global notebook variable. All changes are observable typed updates; no evaluation-order surprises.

### 12.4 Mathematical inspection

```python
selection = fig.select(point=(1.2, 0.4), tolerance_px=7)
selection.source_expression
selection.parameter_values
selection.evaluation_status

fig.annotate(viz.zero_markers(method="exact_when_available"))
fig.annotate(viz.critical_points(method="symbolic_then_numeric"))
fig.link_to_expression_editor()
```

`point=(...)` is a hit-test query in the current view, not a proof that the actual mathematical curve contains precisely the displayed coordinates.

### 12.5 Complex functions

```python
z = symbol("z")
view = viz.complex_plot(
    log(z), z=(-2-2j, 2+2j),
    view=("phase", "logabs"), branch="principal",
    show=("cuts", "poles", "zeros"),
)
view.show()
```

### 12.6 Tensor and proof graphics

```python
A = tensor("A", slots=(V.up, V.down))
B = tensor("B", slots=(V.up, V.down))
C = tensor("C", slots=(V.up,))

e = A[a, -b] * B[b, -c] * C[c]
viz.tensor_network(e, show=("slots", "spaces", "variance")).show()

trace = algorithm_trace(e, "canonicalize_indices")
viz.proof_steps(trace, layout="timeline").show()
```

### 12.7 Publication export and composition

```python
left = viz.plot(sin(x), x=(0, 10), theme="paper")
right = viz.plot(cos(x), x=(0, 10), theme="paper")
figure = viz.grid([[left, right]], share_x=True, size_in=(7.1, 3.0))

viz.export(figure, "figure.pdf", require_vector_2d=True)
viz.export(figure, "figure.svg")
viz.export(figure, "figure.png", dpi=400)
viz.export(figure, "figure.wviz.json")
viz.export(figure, "figure.html", bundle="offline")
```

All exports share a serialized figure input; the file bytes may differ by renderer/platform, but semantics, data ranges, labels, sources and documented fallback behaviour must agree. Render snapshots receive platform-specific visual regression baselines.

### 12.8 Explicit objects and composition

```python
fig = viz.figure(theme="paper", layout=(1, 2))
fig = fig.add(viz.curve(sin(x), x=(-10, 10)), at=(0, 0))
fig = fig.add(viz.implicit(x*x + y*y - 1, x=(-2, 2), y=(-2, 2)), at=(0, 1))
fig = fig.with_style(font_size=11, axes="boxed")
```

No mutation is implied by `add`/`with_style`. Interactive state is separate and versioned.

### 12.9 Initial public function inventory (proposal)

| Group | Functions / objects | Priority |
|---|---|---|
| Figure creation | `figure`, `plot`, `parametric`, `scatter`, `heatmap`, `contour`, `implicit` | P0–P1 |
| Styling/layout | `theme`, `grid`, `overlay`, `labels`, `legend`, `axis`, `inset` | P0–P1 |
| 3D | `surface`, `parametric_surface`, `mesh`, `volume`, `slice` | P1–P2 |
| Exploration | `explore`, `slider`, `selector`, `path`, `probe`, `animate` | P1 |
| Complex | `complex_plot`, `phase_plot`, `branch_view`, `continuation_view` | P1–P2 |
| Algebra | `tensor_network`, `expression_dag`, `proof_steps`, `rewrite_diff`, `strategy_landscape`, `basis_map` | P1–P2 |
| Trust | `diagnostics`, `sample_report`, `precision_report`, `feature_report` | P0–P1 |
| Export/interop | `export`, `to_json`, `from_json`, `to_matplotlib`, `to_plotly`, `from_data` | P0–P2 |
| Agent-facing | `describe_figure`, `inspect_feature`, `query_region`, `compare_figures`, `view_snapshot` | P1 |

This is an **API inventory**, not a demand to implement every entry before release. Freeze P0 contracts before expanding the catalogue.

---

## 13. Interaction with WolfSymb semantics and verification

### 13.1 Mathematical entity references

Every source object uses immutable identifiers:

- `expression_handle`: content-addressed WolfSymb expression and context.
- `source_path`: typed AST/DAG path or tensor graph port reference.
- `parameter_bindings`: explicit assignments, domain-constrained.
- `numeric_evaluator_id`: versioned evaluator for a declared domain and branch policy.
- `sampling_job_id`: operation, viewport and budget.
- `feature_id`: stable within one expression/context/version, even if render tiles change.

Do not use JavaScript object identities, rendered text offsets or vertex-buffer positions as persistent mathematical identifiers.

### 13.2 Trust categories

```text
Mathematical identity: certified | probabilistic-bound | external | heuristic
Visual feature:        exact-derived | interval-enclosed | sampled | suspected | unknown
Visual geometry:       topology-checked | approximate | incomplete
```

These dimensions are **not interchangeable**. For example, a function may be symbolically certified equal to another function on its common domain while the displayed curves remain approximately sampled.

### 13.3 Symbolic transformations and visual continuity

When WolfSymb replaces `E` by an equivalent `E'`:

- Preserve the view window, camera and user-created marks where semantically meaningful.
- Calculate a provenance map between expressions and graphical layers; if a feature does not have a valid mapping, do not silently attach it to a new expression.
- Show a diff or rerender depending on the transformation.
- Preserve analytic exclusions even if the algebraic form becomes simpler (subject to explicit context semantics).

### 13.4 Operations that produce mathematics

An interactive visual action may request a mathematical operation, but only the kernel may produce the result:

- Select extremum -> derivative/solve or bracketed numerical minimization.
- Select cut -> request analytic continuation with explicit path.
- Select tensor node -> request local contraction/rewrite strategy.
- Select level set -> request implicit set analysis.
- Select two visually coincident curves -> request `equivalent` (tri-state); do not equate them based on pixels.

If the result is `Unknown`, display that status; don't turn it into a positive visual assertion.

---

## 14. Implementation milestones and acceptance gates

**Resource assumption:** 2 focused implementers (one web/graphics, one symbolic/numeric) plus part-time WolfSymb kernel support and physicist review. Elapsed times are design estimates with integration risk, **not commitments**. A solo implementation should narrow scope or extend them significantly.

| Milestone | Indicative period | Scope | Exit gate |
|---|---|---|---|
| **V0: foundation audit & proof of concept** | Weeks 1–3 | Inspect actual WolfSymb IR and Wolfbook output protocol; implement `FigureSpec` v0, minimal line/axes SVG and numeric sample pipeline; one functional plot in Wolfbook. | End-to-end `plot(sin(x))`, one export and one test on macOS/Linux; no new kernel dependencies. |
| **V1: credible scientific 2D** | Weeks 4–10 | Curves, scatter, contour, themes, math labels, parameter explore, adaptive sampling, exclusions, diagnostics, SVG/PDF/PNG export, caching. | F1, F2, basic F5; negative/precision tests pass; published baseline benchmarks. |
| **V2: research differentiators** | Weeks 11–20 | Complex phase view and branch metadata; tensor network viewer; proof visual debugger; Three.js 3D; linked inspectors; API for agents; interactive offline HTML. | F3, F4 and F5; user evaluation by researchers; performance/UX gate. |
| **V3: specialised research visuals** | Weeks 21–32 (optional, parallel research) | Ball-arithmetic enclosures, robust implicit topology, HPL/QSC visualisation, large datasets, GPU refinement, advanced scientific 3D. | Rigour claims supported by references/certificates; topology tests and specialist benchmarks. |

**Contingency:** budget 20–30% for rendering/export bugs, numerical singularities and webview integration. Do not delay V1 just because topology-certified implicit surfaces or HPL continuation remain incomplete.

### 14.1 Suggested independent workstreams

**Graphics/front-end agent** (can begin now): VisualSpec schema, SVG/Canvas output, 3D viewer, hit-testing, export pipeline, VS Code webview interaction and screenshot tests.

**Math/numeric agent:** symbolic expression/assumption adapter, adaptive sampling and domains, evaluator cache, precision metadata, complex phase computation, reliable curve segmentation.

**Algebra visualisation agent:** typed tensor port-graph conversion, DAG and proof-step viewer, annotation and source mapping.

**Integration owner:** stable interfaces, CI/conformance, performance corpus, accessibility and Wolfbook notebook packaging.

These components can be developed concurrently behind an agreed protocol, but ownership of the VisualSpec schema and mathematical semantics must be centralized.

### 14.2 Small-team fallback

If only one engineering agent is available, prioritise:

1. FigureSpec + 2D SVG + source expressions + basic PNG export.
2. Domain-preserving adaptive plots + diagnostics + sliders.
3. Tensor network + complex plots (whichever first flagship user needs).
4. 3D and advanced interop only after the above are robust.

Avoid simultaneously writing a bespoke GPU renderer, numerical solver, typography engine and PDF generator.

---

## 15. Test programme

### 15.1 Test suite structure

```text
tests/viz/
  schema/                # versioned VisualSpec round-trip, malformed input
  semantics/             # domain, assumptions, symbolic source linking
  numerical/             # sampling, precision, interpolation, exceptional sets
  complex/               # branches, phase, contour continuation
  tensors/               # port graph, binders, graded signs, rewrite linkage
  interaction/           # pointer gestures, typed parameter controls, undo
  export/                # PDF/SVG/PNG/HTML semantics and visual baselines
  security/              # hostile expressions, labels, scripts, size caps
  performance/           # viewport/mesh/data size families
  golden/                # F1–F5 and research-specific examples
```

### 15.2 Minimal mathematical golden tests

```python
# Pseudocode target API — not currently executable

def test_analytic_hole():
    ctx = context(function_domain="analytic")
    x = symbol("x", context=ctx)
    f = (x*x - 1)/(x - 1)
    fig = viz.plot(f, x=(-2, 2), context=ctx)
    features = fig.diagnostics().features
    assert any(item.kind == "hole" and item.location == 1 for item in features)
    assert fig.geometry().does_not_connect_across(x=1)


def test_pole_not_connected():
    x = symbol("x")
    fig = viz.plot(1/(x-1), x=(0, 2))
    assert fig.geometry().does_not_connect_across(x=1)


def test_sampling_does_not_claim_completeness():
    x = symbol("x")
    fig = viz.plot(sin(1/x), x=(-0.1, 0.1), quality="adaptive")
    assert fig.diagnostics().global_coverage_certified is False


def test_math_identity_not_inferred_from_pixels():
    a, b = symbols("a b")
    fig = viz.plot([a*a-b*b, (a-b)*(a+b)], a=(-2,2),
                   parameters={b:1})
    assert fig.compare_curves().mathematical_equality_status in {
        "not_requested", "unknown", "certified"
    }
    # If certified, it must include a WolfSymb checker-accepted proof.


def test_visualspec_round_trip(fig):
    assert VisualSpec.from_json(fig.to_json()) == fig.spec


def test_no_untrusted_code_execution():
    hostile = '<svg onload="alert(1)">'
    assert viz.safe_math_label(hostile).has_no_executable_markup()
```

### 15.3 Test table of adversarial plots

| ID | Problem | Expected result | Stage |
|---|---|---|---|
| T01 | Removable singularity in analytic domain | Hole visible, not silently filled | V1 |
| T02 | Simple pole and two-sided limits | Curve split, no false connecting segment | V1 |
| T03 | High-frequency `sin(1/x)` | Underresolution warning near 0 | V1 |
| T04 | `abs(x)` and `x^(1/3)` | Cusp/slope singularity treated correctly or marked unknown | V1 |
| T05 | Rational function where cancellation is ill-conditioned | Warning/precision upgrade | V2 |
| T06 | `exp(1000*x)` and huge/small scales | Overflow handled, axes meaningful | V1 |
| T07 | Complex `log(z)` cut | Principal cut shown; path-aware state | V2 |
| T08 | `sqrt(z)` sheet selection | No silent sheet jump | V2 |
| T09 | `z^3` phase portrait | Correct winding around zero | V2 |
| T10 | Circle implicit curve | Correct geometry under zoom | V1–V2 |
| T11 | Double contour `(r²−1)²=0` | Not falsely classified as empty | V3 |
| T12 | Cusp `y²−x³=0` | Ambiguity/singularity not smoothed into wrong topology | V3 |
| T13 | Empty real locus `x²+y²+1=0` | Correct empty result in exact-supported mode | V3 |
| T14 | Tensor dummy-index renaming | Same network semantics and certificates | V2 |
| T15 | Graded swap of odd factors | Correct sign and visible permutation | V2 |
| T16 | Bianchi proof step | Maps to exact expression and verified certificate | V2 |
| T17 | Multi-page exported figures | Correct text, clipping, colours, math labels | V1 |
| T18 | WebGL context loss | Recoverable view, no notebook crash | V2 |
| T19 | Rapid slider updates | Old result cannot overwrite newest result | V1 |
| T20 | Malformed/oversized VisualSpec | Validation error, no unbounded allocations | V1 |

### 15.4 Visual regression tests

- Browser screenshot baselines for Chrome/Chromium, Safari and Firefox where CI makes this practical.
- Compare plotted data geometry with reference numeric arrays separately from screenshots; pixel diffs alone are fragile to fonts and GPU drivers.
- Test paper styling at 1x/2x DPI, light/dark, exported SVG/PDF and static HTML.
- Verify source-to-feature mappings even when resampling alters vertex IDs.
- Test snapshot/replay with fixed expression/context hashes across fresh notebook sessions.

### 15.5 Differential references

- Mathematica on supported representative cases: formatting/geometry comparison, **not** source copying or a training-data dependency.
- Matplotlib and Plotly for standard data plots and export parity.
- Arb/FLINT or independently implemented slow interval evaluator for rigorous numeric enclosure tests.
- PyVista/VTK for mesh/slice/volume computations once these features are implemented.

Any disagreement triggers a domain/convention check before it is classified as a bug.

---

## 16. Benchmarks and target service-level goals

Targets below are **hypotheses to validate on named hardware**, not claims about achieved speed. Establish a baseline before setting release blockers. Record browser, GPU, OS, kernel version, mesh size and evaluator precision.

| Benchmark | Workload | Metrics | Initial acceptance target |
|---|---|---|---|
| B01 | `sin(x)` 1,000 samples 2D | time-to-first-visible, full ready | Interactive feel; aim p95 below 300 ms warmed, with setup separately reported |
| B02 | Adaptive rational curve with several poles | evaluations, false connections, sample count, time | Zero known-pole false connections; speed compared fairly to Mathematica/Matplotlib |
| B03 | Slider updating a cheap compiled 1D function | input-to-paint p50/p95, dropped frames | Aim 30 fps during drag in warm preview; degrade predictably |
| B04 | Complex `log(z)` 512×512 tile | viewport render/evaluation time, colour correctness | Fast progressive tiles; no unreported branch convention |
| B05 | 3D mesh 200k triangles | fps, memory, pick accuracy | Aim 30 fps on chosen desktop baseline; do not universalise |
| B06 | Million-point scatter | initial memory, pan latency, tile time | Responsive aggregated view rather than 1M SVG nodes |
| B07 | Tensor graph 100 factors and 200 slots | layout latency, hit-test correctness, fidelity | All ports and binders preserved; navigable layout |
| B08 | Derivation history 1,000 states | timeline latency, storage size | Virtualised view; no DOM node per hidden state |
| B09 | Repeated heavy resize/slider events | cancellation, stale updates, cache hit | Zero stale overwrite, bounded memory |
| B10 | PDF/SVG export | vector fidelity, file size, labels, raster warnings | All 2D line/text layers vector; explicit raster report for 3D |
| B11 | Vary requested numerical precision | enclosure reliability, runtime, unresolved coverage | No false rigorous label; accuracy vs cost published |
| B12 | Offline HTML / portable JSON | exact recovery of state and view | No network dependency in offline bundle; hashes validated |

Report cold/warm runs, memory peaks, failure cases and comparison systems; do not publish only winning examples. Performance is subordinate to correct domains and trustworthy annotations.

---

## 17. Engineering tickets: ready for coding agents

| Ticket | Deliverable | Completion test |
|---|---|---|
| **VIS-001** | Audit actual WolfSymb C++/Python IR, numerical compiler, context/trust API and Wolfbook output integration. Publish ADR. | Source-of-truth interface mapping and two executable integration tests. |
| **VIS-002** | Versioned `VisualSpec` JSON/CBOR schema, binary tile protocol and Python dataclasses. | Round-trip/property fuzzing and version compatibility tests. |
| **VIS-003** | Pure TS 2D SVG `FigureSpec` renderer, axes, pan/zoom, labels and themes. | End-to-end `plot(sin(x))` + screenshot and interaction tests. |
| **VIS-004** | Expression-to-evaluator adapter with context/domain semantics. | Original analytic holes survive a legal simplify/cancel path. |
| **VIS-005** | Adaptive 1D sampler with diagnostics, break segments, precision propagation. | T01–T06 with safety warnings and measured runtimes. |
| **VIS-006** | Parameter controls with typed expressions, cheap preview, cancellable jobs and content-hash caching. | T19; repeatable interactive demo. |
| **VIS-007** | Vector-first SVG/PDF/PNG exporter with complete font/layout/renderer manifest. | F5 (2D portion), T17, B10. |
| **VIS-008** | Complex phase/arg/logmod tile renderer and explicit branch metadata. | T07–T09 and F3. |
| **VIS-009** | Three.js surface/mesh camera with picking, clipping and multi-view sync. | 3D interaction + B05; WebGL2 fallback. |
| **VIS-010** | Typed tensor contraction-network compiler and inspector. | T14–T15; round-trip to WolfSymb IR. |
| **VIS-011** | Proof/AST DAG inspector, before/after diff and cost timeline. | T16; stable source links and certificate display. |
| **VIS-012** | View-driven dense-data aggregation and tile protocol. | B06, no invented point hover. |
| **VIS-013** | Arb-based interval enclosure service for selected supported functions. | Independent checks; precision warning tests. |
| **VIS-014** | Advanced implicit curve/surface subdivision and topology safeguards. | T11–T13, honest unsupported status. |
| **VIS-015** | Agent tools `describe_figure`, `inspect_feature`, `query_region`, `export`. | Cross-surface schema conformance and fixed-token summaries. |
| **VIS-016** | VS Code Wolfbook webview adapter and Jupyter adapter. | Same VisualSpec renders in both with consistent semantics. |
| **VIS-017** | User testing and visual quality review with 3–5 physicists. | Recorded changes to default styles and interaction workflow. |
| **VIS-018** | Benchmark suite, nightly metrics, golden gallery, docs and example notebooks. | Release dashboard and reproducible comparisons. |

### 17.1 First two-week sprint

**Day 1–2:** inspect actual WolfSymb APIs and existing Wolfbook view protocol; record ADR-VIS-001 and update interface assumptions.  
**Day 3–5:** implement minimal VisualSpec, `viz.plot(f, x=...)`, source hashing, curve tiles and TS SVG axes.  
**Day 6–7:** implement `FigureSpec.to_json`, exporter and one notebook view.  
**Day 8–9:** add diagnostics (`sample_count`, `domain`, `precision`) and begin explicit discontinuity segmentation.  
**Day 10:** record a demo showing plot, hover, export and a passing minimal test set.

**Demo must be end-to-end rather than cosmetic:** generated from a genuine WolfSymb expression, not a hard-coded sine array, and exported with a valid source manifest.

### 17.2 Agent handoff request (copyable)

> Implement WolfSymb visualization sprint VIS-001–VIS-003. Do not change the mathematical kernel's expression or context semantics without an ADR. Begin by inspecting current implementation, then create versioned VisualSpec, a pure Python `viz.plot` entry point and a browser SVG curve renderer compatible with Wolfbook. Every curve carries expression/context provenance; browser graphics never execute arbitrary code. Supply a functional notebook demonstration, schema round-trip tests, type/size validation, screenshot tests and a benchmark. Explicitly list all unsupported features and assumptions; do not report planned functionality as implemented.

---

## 18. Product positioning and visual identity

**One-sentence pitch:** *WolfSymb turns symbolic mathematics into interactive, inspectable and scientifically trustworthy graphics.*

**More precise research pitch:** *A visual laboratory connected to exact algebra: each graphical feature can be traced to its formula, assumptions, numerical method and proof history.*

### 18.1 Three marketing demonstrations (not empty UI polish)

1. A rational plot showing an excluded point, a pole, sampling uncertainty and an exact factorization side by side.
2. A complex Q-like function showing cuts, zeros and phase, with an interactive path and explicit branch convention.
3. A graded tensor network simplifying through a verified rule, with the signed permutation animated and the source expression highlighted.

These demonstrations explain why WolfSymb is **not just prettier Matplotlib**.

### 18.2 Non-goals at first release

- Reproduce every chart style or specialized statistical chart in Matplotlib/Plotly.
- Clone Mathematica's hundreds of graphics options.
- Build a ray tracer, CAD package, full VTK pipeline or video-editing environment.
- Promise certified topology of arbitrary implicit sets or rigorously correct global plots for arbitrary special functions.
- Make GPU rendering a requirement for the elementary 2D experience.
- Require a neural network to generate plots or interpret their mathematical truth.

---

## 19. Risks and mitigation

| Risk | Impact | Early indicator | Mitigation |
|---|---|---|---|
| Graphical enthusiasm takes effort away from symbolic core | High | New renderer features without working linked expression demo | Ship F1 first; budget a separate bounded workstream. |
| Wrong analytic domains / branch conventions | Very high | False holes/poles or unmarked cut crossings | Context integration and mathematical goldens; explicit unknown status. |
| Slow or unstable notebook rendering | High | Context loss, large payloads, frozen webviews | Shared GPU resources, tile protocol, progressive updates, CPU/SVG fallback. |
| SVG/PDF mismatch with interactive plot | High | Rasterization of required 2D vectors or labels | Dedicated exporter with parity tests and warnings. |
| Overclaiming interval/topology guarantees | Very high | Verified label without certificate/coverage | Scoped algorithms, independent checker, conservative statuses. |
| Rapid changes in browser WebGPU support | Medium | Platform failures or shader regressions | WebGL2 first; optional WebGPU with fallback. |
| UI complexity / option explosion | Medium | Basic plot needs many options | Sensible themes + inspector; typed composition rather than hundreds of flags. |
| Deep coupling to Wolfbook or Jupyter | High | Can't export standalone view | Portable VisualSpec and dedicated adapters. |
| Untrusted expression/label content | High | Script injection in webview or exported HTML | JSON schema validation, sanitisation, CSP, isolated numerical compilation. |
| Renderer and kernel versions drift | Medium | Old figures fail to reopen | Versioned schemas/migrations, captured renderer information. |
| Scope too wide for a small team | High | No stable MVP after V0–V1 | Maintain the V1/V2/V3 feature gates and cut optional features early. |

---

## 20. Important ADRs to decide early

| ADR | Proposed default | Alternatives / evidence required |
|---|---|---|
| VIS-ADR-01 — first renderer | TypeScript SVG/Canvas 2D | Plotly as bootstrap adapter; compare integration cost. |
| VIS-ADR-02 — 3D stack | Three.js WebGL2 | vtk.js for heavy data; WebGPU once compatible. |
| VIS-ADR-03 — source spec | Versioned VisualSpec with immutable mathematical sources | Plotly JSON alone lacks typed symbolic semantics. |
| VIS-ADR-04 — notebook host | Wolfbook primary, Jupyter adapter | Standalone browser initially only for exported HTML. |
| VIS-ADR-05 — numeric backend | WolfSymb evaluator, optional FLINT/Arb | Python NumPy fallback for data-only plots. |
| VIS-ADR-06 — export | Direct SVG vector; headless PDF and explicit raster layers | Matplotlib adapter as early paper-quality fallback. |
| VIS-ADR-07 — update strategy | Preview-then-refine, cancellable job identifiers | Always-live full re-evaluation is too costly on heavy functions. |
| VIS-ADR-08 — verified annotations | Feature-level status, never figure-wide proof by default | Global feature completeness only for supported certified classes. |
| VIS-ADR-09 — style model | Immutable style/theme records | Interactive mutable theme editor emits code/spec deltas. |
| VIS-ADR-10 — identity links | Expression/context hashes + graph paths | Never rely on screen coordinates for source identities. |

---

## 21. References and implementation reading list

**Verified primary documentation and publications consulted for this plan (accessed October 2026):**

| ID | Source | What it establishes |
|---|---|---|
| W01 | [Wolfram Dynamic Visualization](https://reference.wolfram.com/language/guide/DynamicVisualization) | Manipulate, Animate, locators, tooltips, selection and controls. |
| W02 | [Wolfram Plotting Options](https://reference.wolfram.com/language/guide/PlottingOptions.html) | Exclusions, adaptive sampling, precision/quality-related plotting controls. |
| W03 | [Wolfram PlotPoints](https://reference.wolfram.com/language/ref/PlotPoints.html) | Initial samples and recursion-based adaptive refinement. |
| W04 | [Wolfram Manipulate](https://reference.wolfram.com/language/ref/Manipulate.html) and [SynchronousUpdating](https://reference.wolfram.com/language/ref/SynchronousUpdating.html) | Lexical parameter scoping, tracking and synchronous vs asynchronous updates. |
| W05 | [Wolfram ComplexPlot](https://reference.wolfram.com/language/ref/ComplexPlot.html) | Domain colouring and visual interpretation of zeros/poles/cuts. |
| W06 | [Wolfram publication-quality export](https://reference.wolfram.com/language/workflow/MakePublicationQualityGraphics.html) | PDF/SVG and rasterization caveats for 3D. |
| W07 | [Plotly high-performance visualization](https://plotly.com/python/performance/) | WebGL trace types, rasterization in exported vectors, context limits. |
| W08 | [Plotly static export](https://plotly.com/python/static-image-export/) | Kaleido v1/Chrome requirement, PNG/SVG/PDF pathways. |
| W09 | [Plotly figure structure](https://github.com/plotly/plotly.py/blob/main/doc/python/figure-structure.md) | Schema-defined `data`/`layout`/`frames` figure design. |
| W10 | [Matplotlib application interfaces](https://matplotlib.org/stable/users/explain/figure/api_interfaces.html) | Explicit axes and implicit `pyplot` models. |
| W11 | [Matplotlib mplot3d](https://matplotlib.org/stable/api/toolkits/mplot3d.html) | Projected 3D toolkit, scope and tradeoffs. |
| W12 | [Makie backends](https://docs.makie.org/stable/explanations/backends/backends.html) and [Observables](https://docs.makie.org/dev/explanations/observables) | Differentiated GL/Cairo/Web renderers and reactive updates. |
| W13 | [FLINT/Arb real ball arithmetic](https://flintlib.org/doc/arb.html) | Midpoint-radius enclosures, rigorous arithmetic and limits of tightness. |
| W14 | [Plantinga & Vegter, *Isotopic Approximation of Implicit Curves and Surfaces* (2004)](https://doi.org/10.2312/SGP/SGP04/251-260) | Certified topological approximation using interval methods. |
| W15 | [HoloViews large-data guide](https://holoviews.org/user_guide/Large_Data.html) and [Datashader interactivity](https://datashader.org/getting_started/Interactivity.html) | Viewport-driven aggregation and interactive big-data limitations. |
| W16 | [PyVista documentation](https://docs.pyvista.org/) and [vtk.js](https://kitware.github.io/vtk-js/docs/) | 3D scientific mesh/slice/volume methods and browser possibilities. |
| W17 | [Three.js WebGPURenderer](https://threejs.org/manual/pages/webgpurenderer) | WebGPU backend and WebGL2 fallback, experimental-state caveats. |
| W18 | [Vega-Lite grammar](https://vega.github.io/vega-lite/docs/) | Concise declarative, portable visualization specs. |
| W19 | [D3 zoom](https://github.com/d3/d3/blob/main/docs/d3-zoom.md) | Pan/zoom behavior independent of SVG/Canvas representation. |
| W20 | [Plotly self-contained HTML](https://plotly.com/python/interactive-html-export/) | Reproducible web outputs and bundled runtime-size tradeoffs. |
| W21 | [Jupyter widget protocol](https://ipywidgets.readthedocs.io/en/latest/examples/Widget%20Custom.html) | Two-way kernel/front-end communication via comms. |
| W22 | [WebGPU implementation status](https://github.com/gpuweb/gpuweb/wiki/Implementation-Status) | Browser/platform feature variability; need fallback. |
| W23 | [Wolfram TrackedSymbols](https://reference.wolfram.com/language/ref/TrackedSymbols.html) | Dependency-tracking options and evaluation pitfalls. |

All runtime libraries' exact licence terms and current API stability must be checked at pinned versions. Descriptions above are bounded to their documented features, and the proposed WolfSymb differentiation is a design hypothesis awaiting user evaluation and benchmarks.

---

## 22. Release recommendation

**First deliver a delightfully good `plot(expr)` and `explore(expr, parameters=...)` that understand symbolic domains and provide research-quality PDF/SVG export.** Do not block that on GPU/3D or certified global geometry.

Then differentiate sharply from general plotting tools by shipping two unmistakable experiences: **complex analytic structure** and **interactive tensor/proof networks**, each linked to the WolfSymb mathematical kernel. These will demonstrate a new category of software: not a plotter beside a CAS, but a **visual interface to symbolic reasoning**.

**The first visible success criterion:** in a Wolfbook notebook, a researcher can create a plot from an exact formula, inspect the origin and reliability of a suspicious feature, change a mathematical parameter interactively, and export a reproducible paper-quality figure—all without leaving the notebook or losing the underlying mathematics.

