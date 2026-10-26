"""Reference sources: plotting from scripts (.ws) and from Python (wolfsymb.viz).

The script builtins and the four Python exports (`plot`, `explore`, `sample_plot`, `enclosure_plot`) have
hand-written pages. The `wolfsymb.viz` functions are named `viz.<name>`; the ones that correspond to a
Mathematica plot family (and the main scene and composition tools) are written by hand with an executed example,
the rest are generated from the signature, with a summary from `_SUMMARY` below (checked against the code)."""

import inspect

from build_reference import entry

GV = ["visualization"]
SETUP = ("x, y, z, t, a, b, u, v = symbols('x y z t a b u v')\n"
         "from wolfsymb import viz\n")
WS = "wolfsymb.script"


def ws(*lines):
    return "%ws\n" + "\n".join(lines)


GUIDE_SECTIONS = []          # filled at the end of the file


GUIDE = dict(
    name="visualization",
    title="Plotting: scripts and wolfsymb.viz",
    summary="""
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
""",
    sections=GUIDE_SECTIONS,
    tutorial="""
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
""",
)

# ---------------------------------------------------------------------------------------------- script builtins

SCRIPT_OPTIONS_NOTE = ("Options are distinct string rules after the expression and the ranges: `\"title\" -> \"sine\"`. "
                       "A repeated or unknown option, or a non-rule argument, is an error. Integer options "
                       "(`width`, `height`, `resolution`, `samples`, `cells`, `digits`, `prec`) take exact integers; "
                       "numbers must be integers or fractions, not `2.5`.")
FIG_NOTE = ("The value is a `Figure`; the echo is `Figure(<schema>, <width>x<height>, <hash>)` (the hash identifies "
            "the specification). It is stored in the script's figure list (at most 64 per script, used by "
            "`wolfsymb run --figures` and `--md`).")
RANGE_NOTE = ("A range is `{x, a, b}` (also `list(x, a, b)`); a native range such as `{x, 0, 2 pi}` takes exact "
              "bounds (`pi`, fractions), converted to float64. The variable is bound for the expression only: an "
              "existing value of `x` in the script is not used and not changed.")


# Setup for script examples that write files: a script interpreter whose variable `tmp` names a fresh temporary
# directory (tools/build_reference.py reuses the interpreter stored as __ws__).
WS_TMP = SETUP + ("import io, tempfile\nfrom wolfsymb.script import Interpreter\n"
                  "__ws__ = Interpreter(io.StringIO(), echo=True)\n__ws__.echo_source = False\n"
                  "__ws__.run('tmp := \"%s\"\\n' % tempfile.mkdtemp(), '<setup>')\n")


def S(name, usage, details, examples, related=(), options=None, aliases=(), conventions=(), **kw):
    return entry(name, usage, module=WS, details=list(details), examples=examples, related=list(related),
                 options=options or {}, aliases=list(aliases), conventions=list(conventions), guides=GV, setup=SETUP,
                 **kw)


SCRIPT = [
    entry("plot",
          [("plot(f, {x, a, b})", "the curve y = f(x) over [a, b], as a figure."),
           ("plot({f, g, ...}, {x, a, b})", "several curves in one figure."),
           ("plot[x : a .. b](f)", "the same, with the range as a binder (one variable, one body)."),
           ("plot(f, {x, a, b}, \"title\" -> t, ...)", "with options as string rules."),
           ("plot(f, x=(a, b), ...)  # Python", "the Python function `wolfsymb.plot` (`viz.plot`): keyword options."),
           ("plot(f, variable=x, domain=(a, b), parameters={p: viz.slider(lo, hi)})  # Python",
            "an explicit variable and controls.")],
          summary="Plot native expressions of one real variable: adaptive sampling, guards, exclusions, parameters.",
          module="wolfsymb", impl="wolfsymb.plot", aliases=["Plot"],
          options={"variable": "the plot variable (a native symbol; keeps assumptions); default: the name of the range keyword",
                   "domain": "(lo, hi) of the variable, with `variable=`",
                   "parameters": "a mapping symbol -> `viz.slider(...)`, `viz.selector(...)` or a fixed number",
                   "exclusions": "x values to exclude, for restrictions lost in an earlier simplification",
                   "title": "figure title (LaTeX allowed)", "xlabel": "x axis label", "ylabel": "y axis label",
                   "labels": "a list of curve labels (LaTeX allowed)", "theme": "\"paper\", \"explore\", \"talk\" or \"dark\"",
                   "quality": "\"adaptive\" (default) or \"preview\" (the lower sampling budget)",
                   "width": "figure width in pixels", "height": "figure height in pixels",
                   "yrange": "(lo, hi) of the y axis (default: from the samples)",
                   "xscale": "\"linear\", \"log\", \"symlog\" or a descriptor such as {'type': 'symlog', 'threshold': 2}",
                   "yscale": "as xscale", "ticks": "explicit ticks {'x': [[value, label], ...]}",
                   "units": "display metadata only: no dimensional checking"},
          details=[RANGE_NOTE,
                   "Script options that apply: `\"title\"`, `\"xlabel\"`, `\"ylabel\"`, `\"labels\"` (a list, one label per "
                   "curve), `\"width\"`, `\"height\"`, `\"theme\"` (`\"paper\"`, `\"explore\"`, `\"talk\"`, `\"dark\"`), `\"quality\"` "
                   "(`\"adaptive\"` or `\"preview\"`), `\"yrange\"` (a two-element list), `\"parameters\"` (a list of rules "
                   "`p -> slider(lo, hi, value)` or `p -> number`).",
                   "Supported mathematics: real constants, sums, products, real powers, `sin`, `cos`, `tan`, `exp`, "
                   "`log`, `abs`, inverse trigonometric and hyperbolic functions, and the real helpers `floor`, `ceil`, "
                   "`sign`, `min`, `max`, piecewise. An unsupported head is an error, never a callback or a kernel call: "
                   "special functions (Bessel, `gamma`, `erf`, elliptic, `zeta`, ...) and `sec`, `csc`, `cot`, `sech`, "
                   "`csch`, `coth` have no browser evaluator (write `1/cos(x)`, or use `samplePlot` / `sample_plot` "
                   "for core Arb samples). A single hypergeometric head (2F1, 1F1, U, 0F1, pFq) without parameters is "
                   "sampled in Python by the FP64 fast path instead (`viz.hyper_plot`).",
                   "Singular points: reciprocal, log and power guards kept in the expression split the curve; sign "
                   "changes found numerically split it too. A hollow marker is an excluded point with an estimated "
                   "finite limit (not a certified removable singularity); amber bands and gaps mark unresolved "
                   "intervals. `fig.diagnostics()` lists samples, exclusions and warnings. Values with |y| > 1e100 are "
                   "omitted.",
                   "Samples are float64 and adaptive; they cannot certify topology or the identity of two curves. "
                   "Applying `cancel` to `(x^2 - 1)/(x - 1)` first discards its restriction `x != 1`; pass "
                   "`exclusions=[1]` to keep the hole.",
                   FIG_NOTE,
                   "Mathematica: `Plot[f, {x, a, b}]`; `PlotLabel`, `AxesLabel`, `PlotLegends`, `PlotRange` become "
                   "`title`, `xlabel`/`ylabel`, `labels`, `yrange`; `PlotStyle`, `Filling` and `Exclusions -> Automatic` "
                   "have no option here (exclusions are detected from the expression)."],
          conventions=["a range is {x, a, b} in scripts and x=(a, b) in Python",
                       "the Python call returns a Figure; nothing is rendered until show/save"],
          examples={"Basic examples": [ws("f := plot(sin(x), {x, 0, 2 pi})", "f"),
                                        "fig = viz.plot(sin(x), x=(0, 6))\nd = fig.spec.to_dict()\n"
                                        "(d['schema'], len(d['layers']), d['domain'])"],
                    "Scope": [ws("plot({sin(x), cos(x)}, {x, 0, 2 pi}, \"labels\" -> {\"sin\", \"cos\"})",
                                 "plot(sin(a x), {x, 0, 6}, \"parameters\" -> {a -> slider(1, 3, 2)})",
                                 "plot(1/x, {x, -2, 2}, \"yrange\" -> {-5, 5}, \"title\" -> \"pole\")",
                                 "plot(sin(x), {x, 0, 6}, \"theme\" -> \"dark\", \"width\" -> 600, \"height\" -> 300)"),
                              "fig = viz.plot((x*x - 1)/(x - 1), x=(-3, 3))\n"
                              "fig.diagnostics()['layers'][0]['exclusions']"],
                    "Properties and relations": [
                        "# A range binder shadows an existing value only inside the expression.",
                        ws("u := 17", "g := plot[u : -3 .. 3](sin(u))", "check(u = 17)", "g"),
                        "# The same figure from Python and from the script has the same specification.",
                        "from wolfsymb.script import run_text\nimport io\nout = io.StringIO()\n"
                        "run_text('f := plot(sin(x), {x, 0, 6}, \"title\" -> \"s\")\\nf\\n', out=out)\n"
                        "g = viz.plot(sin(x), x=(0, 6), title='s')\n"
                        "repr(g) in out.getvalue()"],
                    "Possible issues": [
                        "# raises: a repeated or unknown option is refused.\n"
                        "from wolfsymb.script import run_text\nimport io\n"
                        "run_text('plot(sin(x), {x, 0, 6}, \"title\" -> \"a\", \"title\" -> \"b\")\\n', out=io.StringIO())"]},
          related=["plot3d", "parametricPlot", "samplePlot", "explore", "viz.parametric", "gridPlot"],
          setup=SETUP, guides=GV),

    S("plot3d",
      [("plot3d(f, {x, a, b}, {y, c, d})", "the surface z = f(x, y) over the rectangle."),
       ("plot3d(f, {x, a, b}, {y, c, d}, \"resolution\" -> n, ...)", "with options as string rules.")],
      [RANGE_NOTE.replace("A range is", "Both ranges are required; a range is"),
       "Options: `\"resolution\"` (grid points per axis, default 32), `\"title\"`, `\"xlabel\"`, `\"ylabel\"`, `\"width\"`, "
       "`\"height\"`, `\"theme\"`, `\"parameters\"`, `\"label\"`, `\"quality\"`.",
       "The surface is sampled locally; cells where the expression is not finite or crosses a guard (a pole, a "
       "branch) stay gaps. The viewer orbits, pans and zooms, offers perspective and orthographic cameras, and exports "
       "vector SVG (projected geometry) or a raster of the current GPU view.",
       "The ordinary function form is required for two variables: the binder `plot3d[x : a .. b](f)` takes one.",
       FIG_NOTE, "Mathematica: `Plot3D[f, {x, a, b}, {y, c, d}]`; `PlotPoints` is `\"resolution\"`."],
      {"Basic examples": [ws("plot3d(sin(x) cos(y), {x, -3, 3}, {y, -3, 3})"),
                          "fig = viz.surface(sin(x)*cos(y), x=(-3, 3), y=(-3, 3))\n"
                          "[n['kind'] for n in fig.spec.to_dict()['three']['nodes']]"],
       "Scope": [ws("plot3d(sin(x y), {x, -2, 2}, {y, -2, 2}, \"resolution\" -> 24, \"title\" -> \"ripple\")",
                    "plot3d(sqrt(1 - x^2 - y^2), {x, -1, 1}, {y, -1, 1})")]},
      related=["viz.surface", "densityPlot", "contourPlot", "viz.parametric_surface"], aliases=["Plot3D"]),

    S("densityPlot",
      [("densityPlot(f, {x, a, b}, {y, c, d})", "a color map of f(x, y) over the rectangle, with a colorbar."),
       ("densityPlot(f, {x, a, b}, {y, c, d}, \"resolution\" -> n, ...)", "with options as string rules.")],
      ["Options: `\"resolution\"` (16 to 256 cells per axis, default 64; a value outside is an error), `\"title\"`, "
       "`\"xlabel\"`, `\"ylabel\"`, `\"width\"`, `\"height\"`, `\"theme\"`, `\"parameters\"`, `\"label\"` (the colorbar label), "
       "`\"component\"`. Any other option, `\"quality\"` included, is a script error naming the accepted forms. Colors, levels and masks are not options in scripts: use "
       "`viz.density` from Python.",
       "The color range is estimated from a 9 x 9 grid at creation and then kept. Nonfinite cells are masked. The "
       "field is a raster layer in exports; axes and text stay vector.", FIG_NOTE,
       "Mathematica: `DensityPlot[f, {x, a, b}, {y, c, d}]`."],
      {"Basic examples": [ws("densityPlot(sin(x y), {x, -3, 3}, {y, -3, 3})"),
                          "fig = viz.density(sin(x*y), x=(-3, 3), y=(-3, 3))\n"
                          "d = fig.spec.to_dict()\n(d['schema'], [(p['kind'], p['mode']) for p in d['plots']])"],
       "Scope": [ws("densityPlot(x^2 - y^2, {x, -2, 2}, {y, -2, 2}, \"resolution\" -> 32, \"label\" -> \"u\")")]},
      related=["viz.density", "contourPlot", "plot3d"], aliases=["DensityPlot"]),

    S("contourPlot",
      [("contourPlot(f, {x, a, b}, {y, c, d})", "contour lines of f(x, y) over the rectangle (nine levels)."),
       ("contourPlot(f, {x, a, b}, {y, c, d}, \"resolution\" -> n, ...)", "with options as string rules.")],
      ["Same ranges and options as `densityPlot`. Levels, filled contours, labels and the implicit form `f = level` "
       "need the Python functions `viz.contour`, `viz.contourf` and `viz.implicit`.",
       "Contour extraction splits each grid cell and interpolates linearly; it cannot certify small components, "
       "tangencies or unsampled oscillations. Unresolved cells have an amber overlay.", FIG_NOTE,
       "Mathematica: `ContourPlot[f, {x, a, b}, {y, c, d}]`."],
      {"Basic examples": [ws("contourPlot(x^2 + y^2, {x, -3, 3}, {y, -3, 3})"),
                          "fig = viz.contour(x*x + y*y, x=(-3, 3), y=(-3, 3), levels=[1, 4])\n"
                          "d = fig.spec.to_dict()\n[(p['kind'], p['mode'], p['levels']) for p in d['plots']]"],
       "Scope": [ws("contourPlot(sin(x) cos(y), {x, -3, 3}, {y, -3, 3}, \"resolution\" -> 48)")]},
      related=["viz.contour", "viz.contourf", "viz.implicit", "densityPlot"], aliases=["ContourPlot"]),

    S("parametricPlot",
      [("parametricPlot({fx, fy}, {t, a, b})", "the plane curve (fx(t), fy(t))."),
       ("parametricPlot({fx, fy}, {t, a, b}, \"resolution\" -> n, ...)", "with options as string rules.")],
      [RANGE_NOTE, "The expressions form a list of two; a curve is closed or self-intersecting without special handling. "
       "`\"resolution\"` is 16 to 256 (default 64) and the other options are `\"title\"`, `\"xlabel\"`, `\"ylabel\"`, `\"width\"`, "
       "`\"height\"`, `\"theme\"`, `\"parameters\"`, `\"label\"`, `\"color\"`. Other options (`\"samples\"`, `\"quality\"`, ...) "
       "are a script error (\"parametricPlot does not take the option ...\").",
       "Orientation arrows and coloring by a second expression (`orientation`, `color_by`) are Python options of "
       "`viz.parametric`.", FIG_NOTE, "Mathematica: `ParametricPlot[{fx, fy}, {t, a, b}]`."],
      {"Basic examples": [ws("parametricPlot({cos(t), sin(t)}, {t, 0, 2 pi})"),
                          "fig = viz.parametric([cos(t), sin(t)], t=(t, 0, 2*pi))\n"
                          "d = fig.spec.to_dict()\n[(p['kind'], p['mode']) for p in d['plots']]"],
       "Scope": [ws("parametricPlot({sin(2 t), sin(3 t)}, {t, 0, 2 pi}, \"resolution\" -> 128, \"title\" -> \"Lissajous\")")]},
      related=["viz.parametric", "viz.polar", "plot"], aliases=["ParametricPlot"]),

    S("samplePlot",
      [("samplePlot(f, {x, a, b})", "sample f with the core evaluator (257 points, Arb) into an offline plot."),
       ("samplePlot(f, {x, a, b}, \"samples\" -> n, \"digits\" -> d, \"backend\" -> b, \"component\" -> c)",
        "choose the number of points, the digits, the backend and the component.")],
      ["For functions the browser cannot evaluate (special functions: `besselJ`, `gamma`, polylogarithms...). Each "
       "point keeps its status, radius, midpoint and whether it is certified; unsupported or nonfinite samples remain "
       "gaps. The expression, variable, context and hashes accompany the records.",
       "`\"backend\" -> \"arb\"` (default) records certified point balls; `\"compiled\"` uses the native C code generator "
       "and records float64 estimates with `certified = False`, and raises when a head has no code (`besselJ`). "
       "`\"component\"` is `\"re\"` (default) or `\"im\"`; `\"digits\"` is the working precision (default 30); `\"samples\"` "
       "the number of points.",
       "These are point samples: nothing is claimed between points or beyond the interval. For enclosures use "
       "`enclosurePlot`.", FIG_NOTE, "Python: `sample_plot(f, (x, a, b))`."],
      {"Basic examples": [ws("samplePlot(besselJ(0, x), {x, 0, 20}, \"samples\" -> 65)")],
       "Scope": [ws("samplePlot(gamma(x), {x, 1/2, 4}, \"samples\" -> 33, \"digits\" -> 20)")]},
      related=["sample_plot", "enclosurePlot", "plot"]),

    S("enclosurePlot",
      [("enclosurePlot(f, {x, a, b})", "certified real enclosures of f on 32 fixed boxes of [a, b]."),
       ("enclosurePlot(f, {x, a, b}, \"cells\" -> n, \"prec\" -> p)", "the number of boxes and the working precision in bits.")],
      ["Reuses the core's interval evaluation (`evaluate_box`): each box keeps its exact input and outward float64 "
       "bounds. Only finite, certified, real enclosures are drawn; unknown, unsupported or unresolved boxes remain "
       "explicit records (never invented bounds). A `dependency` flag warns that repeated inputs may widen the "
       "natural interval extension. The statement concerns values on the boxes, not topology.",
       "Options: `\"cells\"` (default 32), `\"prec\"` (bits, default 80), `\"title\"`, `\"width\"`, `\"height\"`, `\"theme\"`.",
       FIG_NOTE, "Python: `enclosure_plot(f, (x, a, b))`; `viz.recheck_enclosures(fig, prec=128)` re-evaluates the boxes."],
      {"Basic examples": [ws("enclosurePlot(sin(x), {x, 0, 6}, \"cells\" -> 16)")],
       "Scope": [ws("enclosurePlot(x^2 - 2, {x, 0, 2}, \"cells\" -> 8, \"prec\" -> 64)")]},
      related=["enclosure_plot", "samplePlot", "plot"]),

    S("listPlot",
      [("listPlot({{x1, y1}, {x2, y2}, ...})", "scatter plot of the points."),
       ("listPlot({y1, y2, ...})", "the values against 1, 2, ...."),
       ("listPlot(data, \"mode\" -> m, \"color\" -> c, \"label\" -> l, ...)", "mode and styling as string rules.")],
      ["`\"mode\"` is one of `\"scatter\"` (default), `\"line\"`, `\"step\"`, `\"stem\"`, `\"area\"`, `\"lollipop\"`...: see `viz.list_plot`. "
       "Other options: `\"title\"`, `\"xlabel\"`, `\"ylabel\"`, `\"width\"`, `\"height\"`, `\"theme\"`, `\"color\"` (a CSS color string), "
       "`\"label\"`, `\"xrange\"` and `\"yrange\"` (two-element lists). Other options (`\"quality\"`, ...) are a script error.",
       "The data are exact numbers (integers, fractions) or float values from the script; rows have stable "
       "identities (`ids` in Python).",
       FIG_NOTE, "Mathematica: `ListPlot` (points) and `ListLinePlot` (`\"mode\" -> \"line\"`)."],
      {"Basic examples": [ws("listPlot({{1, 2}, {2, 5}, {3, 4}})", "listPlot({3, 1, 2})"),
                          "fig = viz.list_plot([(1, 2), (2, 5), (3, 4)])\n"
                          "d = fig.spec.to_dict()\n[(p['kind'], p['mode'], len(p['data'])) for p in d['plots']]"],
       "Scope": [ws("listPlot({{1, 2}, {2, 5}, {3, 4}}, \"mode\" -> \"line\", \"title\" -> \"trend\")",
                    "listPlot({{1, 2}, {2, 5}}, \"color\" -> \"#b94d31\", \"label\" -> \"d\")",
                    "listPlot({{1, 2}, {2, 5}}, \"xrange\" -> {0, 3}, \"yrange\" -> {0, 6})")]},
      related=["viz.list_plot", "viz.list_line", "plot"], aliases=["ListPlot", "ListLinePlot"]),

    entry("slider",
          [("slider(lower, upper)", "a bounded numeric control, starting at lower."),
           ("slider(lower, upper, value)", "starting at value."),
           ("slider(lower, upper, value, step)", "with a step."),
           ("viz.slider(lower, upper, value=None, step=None)  # Python", "the same, `wolfsymb.viz.slider`.")],
          summary="A bounded numeric parameter control, used in the `parameters` option of plots.",
          module="wolfsymb", impl="wolfsymb.viz.slider", aliases=["Slider"],
          details=["A slider is a value; it does nothing until it is the value of a parameter: "
                   "`plot(sin(a x), {x, 0, 6}, \"parameters\" -> {a -> slider(1, 3, 2)})`, or in Python "
                   "`parameters={a: viz.slider(1, 3, value=2)}`. The page then offers the control and re-evaluates the "
                   "plot locally in the browser, with no kernel.",
                   "Bounds and values are converted to float64; the bounds must be finite and lower < upper; the "
                   "value must lie between them. Parameters are keyed by native symbols (identity and context, not the "
                   "printed name); a fixed number instead of a slider (`a -> 2`) gives a constant.",
                   "Compatible parameters share one control across `overlay`, `grid` and `inset`; a reused symbol with "
                   "different bounds is an error (use `shared_parameters=False` to isolate). Discrete choices: "
                   "`viz.selector`; draggable parameter pairs: `viz.locator`; sweeps: `viz.animate`.",
                   "Mathematica: `Slider` is a control; here it is a data value, like the controls of `Manipulate`."],
          examples={"Basic examples": [ws("slider(0, 1)", "slider(1, 3, 2, 1/2)"),
                                        "viz.slider(0, 2, value=1, step=0.5)"],
                    "Scope": [ws("f := plot(sin(a x), {x, -6, 6}, \"parameters\" -> {a -> slider(1/5, 3, 1)})", "f"),
                              "fig = viz.explore(sin(a*x), x=(-6, 6), parameters={a: viz.slider(0.2, 3, value=1)})\n"
                              "fig.spec.to_dict()['inputs']"]},
          related=["explore", "viz.selector", "viz.locator", "viz.animate", "plot"], setup=SETUP, guides=GV),

    entry("gridPlot",
          [("gridPlot({fig1, fig2, ...})", "a grid of figures, two columns by default."),
           ("gridPlot({{fig1, fig2}, {fig3, fig4}})", "explicit rows."),
           ("gridPlot(figures, \"title\" -> t, \"width\" -> w, ...)", "options as string rules.")],
          summary="Arrange figures in a grid document (several panels, shared controls).",
          module=WS, aliases=["GraphicsGrid"],
          details=["Takes a flat list or a list of rows of figures; the options that apply are `\"title\"`, `\"width\"`, "
                   "`\"height\"`, `\"theme\"`. `columns`, `sharex`, `sharey`, `names`, `legend` and `colorbars` of `viz.grid` "
                   "are not available as script options.",
                   "Compatible parameter controls are shared across the panels; the result is a `wolfsymb.visual/3` "
                   "document (v1 to v4 leaves keep their own cameras). At most 16 panels. The figures are not changed.",
                   FIG_NOTE, "Mathematica: `GraphicsGrid[{{g1, g2}, {g3, g4}}]`."],
          examples={"Basic examples": [ws("a := plot(sin(x), {x, 0, 6})", "b := plot(cos(x), {x, 0, 6})",
                                           "gridPlot({{a, b}})")],
                    "Scope": [ws("a := plot(sin(k x), {x, 0, 6}, \"parameters\" -> {k -> slider(1, 3, 1)})",
                                 "b := plot(cos(k x), {x, 0, 6}, \"parameters\" -> {k -> slider(1, 3, 1)})",
                                 "gridPlot({a, b}, \"title\" -> \"one slider\", \"width\" -> 900)")]},
          related=["viz.grid", "overlayPlot", "viz.inset"], setup=SETUP, guides=GV),

    entry("overlayPlot",
          [("overlayPlot({fig1, fig2, ...})", "one figure with the curves of all in a single coordinate system."),
           ("overlayPlot(figures, \"title\" -> t, ...)", "options as string rules.")],
          summary="Draw figures on top of each other in one coordinate system.",
          module=WS,
          details=["Takes leaf figures (`plot`, `listPlot`, ...); the independent variables are matched by position, the "
                   "domains are united. At most eight curves. Sources, hashes and contexts are retained "
                   "(`overlay_sources`). Add annotations to a leaf before overlaying.",
                   "Options: `\"title\"` and the other string rules `viz.overlay` accepts. `variable -> identity` and "
                   "`shared_parameters` are not script options.",
                   FIG_NOTE, "Mathematica: `Show[g1, g2]` (not aliased: `Show` is a general function)."],
          examples={"Basic examples": [ws("a := plot(sin(x), {x, 0, 6})", "b := plot(cos(x), {x, 0, 6})",
                                           "overlayPlot({a, b})")]},
          related=["viz.overlay", "gridPlot", "plot"], setup=SETUP, guides=GV),

    entry("expressionGraph",
          [("expressionGraph(expr)", "the expression as a shared directed acyclic graph."),
           ("expressionGraph(expr, \"title\" -> t)", "with a title.")],
          summary="The hash-consed expression DAG of an expression, as an inspectable diagram.",
          module=WS,
          details=["Repeated subexpressions are one node. Exact argument slots and source paths are kept, so the "
                   "diagram can be turned back into the expression (`viz.diagram_source`). Select a node to see its "
                   "LaTeX and source; subtrees collapse. At most 256 nodes (`max_nodes`), 4096 tree occurrences, "
                   "argument depth 48. The figure is at least 640 x 420: `\"width\"` below that is an error.",
                   FIG_NOTE],
          examples={"Basic examples": [ws("expressionGraph(sin(x)^2 + cos(x))")],
                    "Scope": [ws("expressionGraph((x + 1)^2 + (x + 1)^3, \"title\" -> \"shared x + 1\")")]},
          related=["viz.expression_graph", "tensorNetwork", "viz.diagram_source"], setup=SETUP, guides=GV),

    entry("tensorNetwork",
          [("tensorNetwork(expr)", "the tensor expression as a typed port graph."),
           ("tensorNetwork(expr, \"title\" -> t, ...)", "options as string rules.")],
          summary="A typed tensor network diagram of an abstract-index tensor expression.",
          module=WS,
          details=["The argument must be a tensor expression (built from `tensorHead`, `indexSpace`, ...); anything else "
                   "is an error (`tensor_network needs TensorExpr`). Every factor keeps its slots, index spaces, "
                   "variance and contraction bindings; free indices have external legs; upper and lower variance are "
                   "shown by arrows.",
                   "`canonical` and `symmetry` of `viz.tensor_network` are not script options.", FIG_NOTE],
          examples={"Basic examples": [ws("L := indexSpace(\"L\", 4)", "indices(L, a, b)",
                                           "T := tensorHead(\"T\", {L, L})", "V := tensorHead(\"V\", {L})",
                                           "tensorNetwork(T(a, -b) V(b))")]},
          related=["viz.tensor_network", "expressionGraph"], guides=GV, setup=SETUP),

    entry("savePlot",
          [("savePlot(fig, path)", "write the figure to a file; returns the path.")],
          summary="Write a figure to .html, .json, .svg, .pdf or .png.",
          module=WS,
          details=["The format follows the extension: `.html` a self-contained interactive page (about 1.7 MB: the "
                   "renderer and math glyphs are embedded), `.json` the canonical specification, `.svg` a vector "
                   "image (needs Node), `.pdf` and `.png` the optional CairoSVG export (`pip install "
                   "'wolfsymb[viz-export]'`; an adjacent `.manifest.json` is written).",
                   "The first argument must be a figure and the second a string. Relative paths are relative to the "
                   "current directory.",
                   "Mathematica: `Export[path, fig]` (not aliased)."],
          examples={"Basic examples": [
              "# The call writes a file, so the example runs in a temporary directory.",
              "import io, os, tempfile\nfrom wolfsymb.script import run_text\nd = tempfile.mkdtemp()\n"
              "out = io.StringIO()\nrun_text(f'f := plot(sin(x), {{x, 0, 6}})\\nsavePlot(f, \"{d}/sine.json\")\\n', out=out)\n"
              "sorted(os.listdir(d))"],
              "Scope": ["# In a script, `savePlot(f, \"sine.html\")` writes the interactive page into the current directory. "
                        "Here `tmp` holds the name of a temporary directory; `void` suppresses the echo of the path.",
                        ws("f := plot(sin(x), {x, 0, 6}, \"title\" -> \"sine\")",
                           "void(savePlot(f, stringJoin(tmp, \"/sine.html\")))",
                           "void(savePlot(f, stringJoin(tmp, \"/sine.json\")))", "f")]},
          related=["publishPlot", "plot", "viz.Figure"], setup=WS_TMP, guides=GV),

    entry("publishPlot",
          [("publishPlot(fig, directory)", "write a publication bundle; returns the path of its manifest.")],
          summary="Write a reproducible publication bundle: HTML, JSON, SVG and a manifest.",
          module=WS,
          details=["The bundle contains `figure.html`, `figure.json`, `figure.svg`, `index.html` and `manifest.json` "
                   "(sources, hashes, sampling settings, fonts, raster layers). The SVG needs Node. Check a bundle "
                   "offline with `viz.verify_publication(directory)`.",
                   "`wolfsymb run --figures file.ws` publishes every figure of a script beside it, with an index."],
          examples={"Basic examples": [
              "# The call writes a directory, so the example runs in a temporary one.",
              "import io, os, tempfile\nfrom wolfsymb.script import run_text\nd = tempfile.mkdtemp()\n"
              "out = io.StringIO()\nrun_text(f'f := plot(sin(x), {{x, 0, 6}})\\npublishPlot(f, \"{d}/pub\")\\n', out=out)\n"
              "sorted(os.listdir(d + '/pub'))"],
              "Scope": ["# The same in a script; `tmp` holds the name of a temporary directory and `void` suppresses the "
                        "echo of the manifest path.",
                        ws("f := plot(sin(x), {x, 0, 6})", "void(publishPlot(f, stringJoin(tmp, \"/pub\")))", "f")]},
          related=["savePlot", "viz.verify_publication", "viz.Figure"], setup=WS_TMP, guides=GV),
]

# ---------------------------------------------------------------------------------------------- Python exports

PYTHON = [
    entry("explore",
          [("explore(f, x=(a, b), parameters={p: viz.slider(lo, hi, value)})", "plot with bounded controls evaluated in the browser."),
           ("explore(f, variable=x, domain=(a, b), parameters=..., **options)", "an explicit variable.")],
          summary="Plot an expression with sliders: the controls are evaluated entirely in the browser.",
          module="wolfsymb", impl="wolfsymb.explore", aliases=["Manipulate"],
          details=["`explore` is `plot` with required `parameters`; every option of `plot` applies. The saved page keeps "
                   "working with no Python or kernel: slider drag uses a preview budget and refines adaptively.",
                   "Parameters are keyed by native symbols; a value may be a `viz.slider`, a `viz.selector` or a fixed "
                   "number (no control).",
                   "Mathematica: `Manipulate[Plot[...], {a, lo, hi}]`; the controlled content is a native expression "
                   "(no arbitrary code), so it covers the `Manipulate` of a plot, not general dynamic content."],
          examples={"Basic examples": ["fig = viz.explore(sin(a*x), x=(-6, 6), parameters={a: viz.slider(0.2, 5, value=1.5)})\n"
                                       "[i['name'] for i in fig.spec.to_dict()['inputs']]"],
                    "Scope": ["fig = viz.explore(sin(a*x)/(1 + b*x*x), x=(-8, 8), parameters={a: viz.slider(.2, 5, value=1.5),"
                              " b: viz.slider(0, 2, value=.25)}, title=r'f(x;a,b)')\n[i['name'] for i in fig.spec.to_dict()['inputs']]"],
                    "Possible issues": ["# raises: parameters are required (use plot for a fixed curve).\nviz.explore(sin(x), x=(0, 1))"]},
          related=["plot", "slider", "viz.selector"], setup=SETUP, guides=GV),

    entry("sample_plot",
          [("sample_plot(f, (x, a, b), samples=257, backend=\"arb\", digits=30, component=\"re\")",
            "sample f with the core evaluator into an offline plot."),
           ("sample_plot(f, (x, a, b), time_limit=s, cancel=callable)", "bounded in time, cancellable.")],
          summary="Sample a native core expression, including special functions, into an offline plot.",
          module="wolfsymb", impl="wolfsymb.sample_plot",
          details=["Uses `evaluate_batch`: each point keeps its status, radius, decimal midpoint, certification flag and "
                   "failure message; unsupported or nonfinite samples remain gaps; the native expression, variable, "
                   "context and hashes accompany the records.",
                   "`backend=\"arb\"` records certified point balls; `\"compiled\"` uses the native C code generator and "
                   "records float64 estimates (`certified=False`); it does not replace Arb silently. `cancel` is a local "
                   "callable checked between bounded chunks and is never saved.",
                   "Fixed point samples make no claim between points or beyond the interval."],
          examples={"Basic examples": ["fig = sample_plot(besselJ(0, x), (x, 0, 10), samples=9)\n"
                                       "d = fig.spec.to_dict()\n[(p['kind'], p['mode']) for p in d['plots']]"],
                    "Scope": ["fig = sample_plot(gamma(x), (x, 1, 4), samples=7, digits=20)\n"
                              "fig.spec.to_dict()['provenance']['trust']"]},
          related=["samplePlot", "enclosure_plot", "plot"], setup=SETUP, guides=GV),

    entry("enclosure_plot",
          [("enclosure_plot(f, (x, a, b), cells=32, prec=80)", "certified real enclosures on fixed boxes."),
           ("enclosure_plot(f, (x, a, b), time_limit=s, cancel=callable)", "bounded in time, cancellable.")],
          summary="Certified enclosures of a function on fixed boxes, from the core interval evaluator.",
          module="wolfsymb", impl="wolfsymb.enclosure_plot",
          details=["Uses `evaluate_box`; only finite, certified, real boxes are drawn. Unknown, unsupported and "
                   "unresolved boxes stay as explicit records; a certified complex box is kept by status but not drawn. "
                   "The bounds concern function values on the boxes, not topology. `viz.recheck_enclosures(fig, prec=128)` "
                   "re-evaluates the retained boxes and reports statuses and containment."],
          examples={"Basic examples": ["fig = enclosure_plot(sin(x), (x, 0, 6), cells=8)\n"
                                       "d = fig.spec.to_dict()\n(d['schema'], len(d['scene']))"],
                    "Properties and relations": ["fig = enclosure_plot(sin(x), (x, 0, 6), cells=8)\n"
                                                 "r = viz.recheck_enclosures(fig, prec=128)\n(type(r).__name__, len(r))"]},
          related=["enclosurePlot", "sample_plot", "viz.recheck_enclosures"], setup=SETUP, guides=GV),
]

# ---------------------------------------------------------------------------------------------- viz entries

OPT2D = {
    "title": "the figure title (LaTeX allowed)", "xlabel": "x axis label", "ylabel": "y axis label",
    "width": "figure width in pixels", "height": "figure height in pixels",
    "theme": "\"paper\", \"explore\", \"talk\" or \"dark\"",
}


def V(name, usage, summary, examples, aliases=(), details=(), options=None, related=(), conventions=(),
      sec="Basic examples", setup=SETUP, **kw):
    """A hand-written viz.<name> page; `examples` is a list of Basic examples or a dict of sections."""
    ex = examples if isinstance(examples, dict) else {sec: list(examples)}
    return entry(f"viz.{name}", usage, summary=summary, module="wolfsymb.viz", impl=f"wolfsymb.viz.{name}",
                 aliases=list(aliases), details=list(details), options=options or {}, related=list(related),
                 conventions=list(conventions), examples=ex, setup=setup, guides=GV, **kw)


KIND2 = "d = fig.spec.to_dict()\n[(p['kind'], p['mode']) for p in d['plots']]"
KIND3 = "[n['kind'] for n in fig.spec.to_dict()['three']['nodes']]"
RANGES2 = ("The ranges are keyword arguments: `x=(lo, hi)`, `y=(lo, hi)` (a variable can be given as `(symbol, lo, hi)` "
           "when two symbols are ambiguous).")
RANGES3 = "The ranges are keyword arguments `x=(lo, hi)`, `y=(lo, hi)`, `z=(lo, hi)`."
NATIVE = ("Expressions are native WolfSymb expressions, not Python callables; use exact constants "
          "(`rational(15, 100)*y`, not `.15*y`). Unsupported heads fail at construction.")
FIELD_OPTS = {
    "levels": dict(type="int | list", default=9, doc="a count of automatic levels or an explicit list (up to 32)"),
    "colors": dict(type="str", default="viridis", doc="a palette name (\"viridis\", \"diverging\", ...) or a list of colors"),
    "color_range": dict(type="(lo, hi)", default=None, doc="fixed color range for comparable panels (default: estimated from a 9 x 9 grid at creation)"),
    "norm": dict(type="str", default="linear", doc="\"linear\", \"log\", \"symlog\" or \"cyclic\""),
    "resolution": dict(type="int", default=64, doc="cells per axis (at most 128 for scalar grids)"),
    "show_colorbar": dict(type="bool", default=True, doc="draw the colorbar (at most two per leaf)"),
    "mask": dict(type="Condition", default=None, doc="a condition (`viz.gt(...)`, `&`, `|`) excluding cells"),
    "labels": dict(type="bool", default=False, doc="label the isolines"),
    "parameters": dict(type="dict", default=None, doc="a mapping symbol -> slider or number"),
}

HAND = [
    V("parametric", [("viz.parametric([fx, fy], t=(t, lo, hi))", "the plane curve (fx(t), fy(t))."),
                     ("viz.parametric(..., orientation=True, color_by=expr, resolution=n)", "arrows, coloring by an expression, 16 to 256 samples.")],
      "A parametric plane curve from two native expressions.",
      ["fig = viz.parametric([cos(t), sin(t)], t=(t, 0, 2*pi))\n" + KIND2,
       "fig = viz.parametric([sin(2*t), sin(3*t)], t=(t, 0, 2*pi), resolution=128, orientation=True)\n" + KIND2],
      aliases=["ParametricPlot"],
      details=["Closed and self-intersecting curves need no special handling. `color_by` colors by a scalar expression of "
               "`t` and shares a colorbar. " + NATIVE, "Script: `parametricPlot`."],
      related=["parametricPlot", "viz.polar", "viz.parametric3d"]),
    V("polar", [("viz.polar(r, theta=(t, lo, hi))", "the curve r(t) in polar coordinates."),
                ("viz.polar(r, variable=t)", "with the default angle range 0 to 2 pi.")],
      "A polar plot r = f(theta), angles in radians.",
      ["fig = viz.polar(1 + cos(t), theta=(t, 0, 2*pi))\n" + KIND2,
       "fig = viz.polar(1 + cos(t), variable=t)\n" + KIND2],
      aliases=["PolarPlot"],
      details=["A negative radius maps through the usual Cartesian convention. For supplied data see `viz.list_polar` "
               "(`degrees=True` for degree data)."],
      related=["viz.parametric", "viz.list_polar"]),
    V("fill_between", [("viz.fill_between(upper, lower=0, x=(lo, hi))", "the ribbon between two expressions.")],
      "A filled region between two curves, recomputed on every camera edit.",
      ["fig = viz.fill_between(sin(x), 0, x=(-3, 3))\n" + KIND2],
      details=["Both boundary programs are retained, so the ribbon follows zoom and parameter changes. For stacked "
               "analytic ribbons use `viz.stacked_curves`, for supplied series `viz.stacked_area`."],
      related=["viz.stacked_curves", "viz.band", "plot"]),
    V("density", [("viz.density(f, x=(lo, hi), y=(lo, hi))", "a color map of f(x, y) with a colorbar.")],
      "Density plot of a scalar field of two variables.",
      ["fig = viz.density(sin(x*y), x=(-3, 3), y=(-3, 3))\n" + KIND2,
       "fig = viz.density(sin(x)*cos(y), x=(-3, 3), y=(-3, 3), mask=viz.gt(x*x + y*y, 1), colors='diverging', color_range=(-1, 1))\n" + KIND2],
      aliases=["DensityPlot"], options=FIELD_OPTS,
      details=[RANGES2, NATIVE, "The grid is an explicit raster layer in exports; nonfinite cells are masked. "
               "Script: `densityPlot`."],
      related=["densityPlot", "viz.contour", "viz.heatmap", "viz.region"]),
    V("contour", [("viz.contour(f, x=(lo, hi), y=(lo, hi), levels=9)", "contour lines of f(x, y).")],
      "Contour plot (isolines) of a scalar field.",
      ["fig = viz.contour(x*x + y*y, x=(-3, 3), y=(-3, 3), levels=[1, 4])\n" + KIND2],
      aliases=["ContourPlot"], options=FIELD_OPTS,
      details=[RANGES2, "Each grid cell is split around its centre and interpolated linearly on the triangle edges; masked, "
               "nonfinite and branch-cut cells are skipped and counted. `viz.contourf` fills between levels.",
               "Script: `contourPlot`."],
      related=["contourPlot", "viz.contourf", "viz.implicit", "viz.density"]),
    V("contourf", [("viz.contourf(f, x=(lo, hi), y=(lo, hi), levels=9)", "filled contours of f(x, y).")],
      "Filled contour plot of a scalar field.", ["fig = viz.contourf(x*x + y*y, x=(-3, 3), y=(-3, 3), levels=[1, 4, 9])\n" + KIND2],
      options=FIELD_OPTS, details=[RANGES2], related=["viz.contour", "viz.density"]),
    V("implicit", [("viz.implicit(f, level=0, x=(lo, hi), y=(lo, hi))", "the sampled curve f(x, y) = level.")],
      "Implicit curve f(x, y) = level, including disconnected components.",
      ["fig = viz.implicit(x*x + y*y - 1, x=(-2, 2), y=(-2, 2))\n" + KIND2,
       "fig = viz.implicit(x*x + y*y, level=2, x=(-2, 2), y=(-2, 2))\n" + KIND2],
      aliases=["ContourPlot"],
      details=[RANGES2, "No root isolation or topology guarantee: tangencies and small components can be missed; "
               "unresolved cells carry an amber overlay.", "Mathematica: `ContourPlot[f == level, ...]`."],
      related=["viz.contour", "viz.region", "viz.implicit_plot3d"]),
    V("region", [("viz.region(condition, x=(lo, hi), y=(lo, hi), hatch=False)", "the region where a condition holds.")],
      "Region plot of a Boolean combination of inequalities.",
      ["fig = viz.region(viz.lt(x*x + y*y, 1), x=(-2, 2), y=(-2, 2))\n" + KIND2,
       "annulus = viz.gt(x*x + y*y, 1) & viz.le(x*x + y*y, 4)\nfig = viz.region(annulus, x=(-3, 3), y=(-3, 3), hatch=True)\n" + KIND2],
      aliases=["RegionPlot"],
      details=["Conditions are built with `viz.lt`, `le`, `gt`, `ge`, `eq` (native predicates) and combined with `&`, `|`, `~` or "
               "`and_`, `or_`, `not_`. Inclusive and equality boundaries are solid, strict ones dashed; `hatch=True` hatches. "
               "The fill is a sampled raster: it does not claim an exact set."],
      related=["viz.implicit", "viz.lt", "viz.density"]),
    V("vector", [("viz.vector([u, v], x=(lo, hi), y=(lo, hi))", "arrows of the planar field (u, v).")],
      "Vector field plot of a planar native field.",
      ["fig = viz.vector([-y, x], x=(-2, 2), y=(-2, 2))\n" + KIND2],
      aliases=["VectorPlot"],
      details=["Arrows can be normalized (`normalize=True`); the color maps the speed. For supplied grids use `viz.vector_data`."],
      related=["viz.stream", "viz.phase_portrait", "viz.vector_plot3d"]),
    V("stream", [("viz.stream([u, v], x=(lo, hi), y=(lo, hi))", "streamlines of the planar field (u, v).")],
      "Streamlines of a planar field.",
      ["fig = viz.stream([-y, x], x=(-2, 2), y=(-2, 2))\n" + KIND2],
      aliases=["StreamPlot"],
      details=["The normalized field is integrated in both directions with adaptive RK4 (step doubling, tolerance "
               "1e-4 of the viewport diagonal, a step budget); each line ends with an explicit reason (boundary, "
               "invalid, stagnation). These are sampled trajectories, not validated ODE solutions. `flow_color=True` "
               "colors by speed, `arrows=False` hides arrowheads."],
      related=["viz.vector", "viz.stream_density", "viz.lic", "viz.phase_portrait"]),
    V("phase_portrait", [("viz.phase_portrait([dx, dy], x=(lo, hi), y=(lo, hi), initial_conditions=[(x0, y0), ...])",
                          "trajectories of the autonomous system x' = dx, y' = dy.")],
      "Phase portrait of a planar ODE system with chosen initial conditions.",
      ["fig = viz.phase_portrait([y, -x], x=(-2, 2), y=(-2, 2), initial_conditions=[(1, 0)])\n" + KIND2],
      details=["Integrates in physical time up to `duration` (default 10) with adaptive RK4; initial conditions are marked, "
               "and each trajectory records why it stopped. Sampled trajectories, not a closed-orbit certificate."],
      related=["viz.stream", "viz.vector"]),
    V("complex_plot", [("viz.complex_plot(f, x=(lo, hi), y=(lo, hi))", "domain coloring of f(z) over the rectangle of the z-plane.")],
      "Domain coloring of a complex function: phase as hue, modulus as brightness.",
      ["fig = viz.complex_plot(z*z, x=(-2, 2), y=(-2, 2))\n" + KIND2],
      aliases=["ComplexPlot"],
      details=["The expression uses a symbol (any name) as the complex variable. Principal branches: the negative real "
               "axis takes the value approached from +i0; sampled seam crossings are omitted. The interpreter covers "
               "arithmetic, elementary functions and `re`, `im`, `conjugate`, `abs`, `arg`; Gamma, HPL and MPL are not "
               "lowered to the browser and fail at construction. `complex_density` and `complex_contour` choose a "
               "component (`re`, `im`, `abs`, `logabs`, `arg`)."],
      related=["viz.re_im", "viz.abs_arg", "viz.complex_lab"], setup=SETUP + "z = symbols('z')[0]\n"),
    V("re_im", [("viz.re_im(f, x=(lo, hi))", "Re f(x) and Im f(x) of a complex expression of a real variable.")],
      "Real and imaginary parts of a function of a real variable, in one plot.",
      ["fig = viz.re_im(exp(I*x), x=(0, 6))\n" + KIND2],
      aliases=["ReImPlot"], details=["Two curves with consistent colors; a complex-valued expression of a real variable."],
      related=["viz.abs_arg", "viz.complex_plot"]),
    V("abs_arg", [("viz.abs_arg(f, x=(lo, hi))", "|f(x)| and arg f(x) in two linked panels.")],
      "Modulus and argument of a complex function of a real variable.",
      ["fig = viz.abs_arg(exp(I*x), x=(0, 6))\nd = fig.spec.to_dict()\n(d['schema'], len(d['panels']))"],
      aliases=["AbsArgPlot"], details=["The result is a two-panel document (`wolfsymb.visual/3`)."],
      related=["viz.re_im", "viz.complex_plot"]),
    V("heatmap", [("viz.heatmap(values, x=None, y=None, colors=\"viridis\")", "a grid of colored cells.")],
      "Heatmap of a rectangular array of numbers (`None` marks missing cells).",
      ["fig = viz.heatmap([[1, 2], [3, 4]])\n" + KIND2,
       "fig = viz.heatmap([[1, 2], [3, None]], x=[0, 1, 4], y=[0, 2, 3])\n" + KIND2],
      aliases=["ArrayPlot", "ListDensityPlot"],
      options={**{k: v for k, v in FIELD_OPTS.items() if k not in ("mask", "parameters")},   # a supplied grid has no parameters
               "mask": dict(type="matrix of bool", default=None, doc="True for cells to leave out (same shape as values)")},
      details=["`x` and `y` give nonuniform cell edges (length n + 1). Nearest-cell sampling; the colorbar uses the actual "
               "mapping. For category names see `viz.categorical_heatmap`, for very large grids `viz.large_heatmap`."],
      related=["viz.matrix_plot", "viz.density", "viz.large_heatmap"]),
    V("matrix_plot", [("viz.matrix_plot(values)", "a matrix as colored cells, first row on top.")],
      "Matrix plot of a numeric array.",
      ["fig = viz.matrix_plot([[1, 0], [0, 1]])\n" + KIND2],
      aliases=["MatrixPlot"], details=["Same options as `viz.heatmap`; `viz.sparsity` shows only the nonzero pattern."],
      related=["viz.heatmap", "viz.sparsity"]),
    V("list_contour", [("viz.list_contour(values)", "contour lines of a scalar grid, bilinear interpolation.")],
      "Contour plot of a supplied rectangular grid.",
      ["fig = viz.list_contour([[0, 1, 2], [1, 2, 3], [2, 3, 4]])\n" + KIND2],
      aliases=["ListContourPlot"], details=["Optional nonuniform node coordinates; `viz.list_contourf` fills between levels."],
      related=["viz.contour", "viz.heatmap"]),
    V("list_plot", [("viz.list_plot(points, mode=\"scatter\", ids=None, color=..., label=..., xrange=None, yrange=None)",
                     "scatter plot of coordinate pairs."),
                    ("viz.list_plot(points, mode=\"line\" | \"step\" | \"stem\" | \"area\" | \"lollipop\")", "other drawing modes.")],
      "Plot of supplied coordinate data; rows have stable identities.",
      ["fig = viz.list_plot([(0, 1), (1, 3), (2, 2)])\n" + KIND2.replace("p['mode'])", "p['mode'], len(p['data']))")],
      aliases=["ListPlot"],
      details=["`points` are (x, y) pairs (missing values as `None`), or with `errors=` uncertainties. `ids` name the rows so "
               "that selections can link panels. `baseline` and `fill` apply to area and stem. Script: `listPlot`. "
               "`viz.list_line`, `step`, `stem`, `area`, `bubble`, `band`, `errorbar` are the same series with a fixed mode.",
               "Supplied data are kept as given: camera operations never rebin them."],
      related=["listPlot", "viz.list_line", "viz.large_list_plot", "viz.errorbar"]),
    V("list_line", [("viz.list_line(points)", "the points joined by a line.")],
      "Line plot of supplied data (`list_plot` with `mode=\"line\"`).",
      ["fig = viz.list_line([(0, 1), (1, 3), (2, 2)])\n" + KIND2], aliases=["ListLinePlot"],
      related=["viz.list_plot", "viz.step"]),
    V("step", [("viz.step(points)", "a step function: the previous y until the next x.")],
      "Step plot of supplied data.", ["fig = viz.step([(0, 1), (1, 3), (2, 2)])\n" + KIND2], aliases=["ListStepPlot"],
      related=["viz.list_line", "viz.stem"]),
    V("stem", [("viz.stem(points)", "vertical stems from a baseline to each point.")],
      "Stem plot of supplied data.", ["fig = viz.stem([(0, 1), (1, 3), (2, 2)])\n" + KIND2],
      related=["viz.list_plot", "viz.step"]),
    V("area", [("viz.area(points)", "the region between a line through the points and a baseline.")],
      "Area plot of supplied data.", ["fig = viz.area([(0, 1), (1, 3), (2, 2)])\n" + KIND2],
      related=["viz.list_line", "viz.stacked_area"]),
    V("errorbar", [("viz.errorbar(points, xerr=None, yerr=None)", "points with symmetric or asymmetric error bars.")],
      "Data with uncertainties.", ["fig = viz.errorbar([(0, 1), (1, 3), (2, 2)], yerr=[.1, .2, .1])\n" + KIND2],
      details=["Errors are supplied or estimated uncertainties, not certified numerical error bounds."],
      related=["viz.list_plot", "viz.band"]),
    V("band", [("viz.band(rows)", "a band through rows (x, lower, upper).")],
      "A band between supplied lower and upper values.", ["fig = viz.band([(0, 1, 2), (1, 2, 4), (2, 1, 3)])\n" + KIND2],
      related=["viz.errorbar", "viz.fill_between"]),
    V("histogram", [("viz.histogram(values, bins=16, weights=None, normalization=\"count\", range=None)", "a histogram of the sample."),
                    ("viz.histogram(values, bins=[e0, e1, ...])", "explicit bin edges.")],
      "Histogram with recorded bin counts, weights and normalization.",
      ["fig = viz.histogram([1, 2, 2, 3, 3, 3], bins=3)\nfig.spec.to_dict()['data_context']['counts']",
       "fig = viz.histogram([1, 2, 2, 3, 3, 3], bins=3, normalization='probability')\nfig.spec.to_dict()['data_context']['heights']"],
      aliases=["Histogram"],
      details=["Bins are left-closed and right-open, the last includes its right edge; mass outside `range` is recorded "
               "(`excluded_weight`). `normalization` is `count`, `probability` or `density`; weights are nonnegative. "
               "The preprocessing happens when the figure is created: zooming does not rebin."],
      related=["viz.ecdf", "viz.kde", "viz.histogram2d", "viz.bar"]),
    V("kde", [("viz.kde(values, weights=None, bandwidth=None)", "a Gaussian kernel density estimate.")],
      "Kernel density estimate of a sample.", ["fig = viz.kde([1, 2, 2, 3, 3, 3, 4])\n" + KIND2], aliases=["SmoothHistogram"],
      details=["Gaussian kernels; without `bandwidth` the Silverman rule with the effective sample size is used and "
               "recorded. At most 2.5 million kernel terms."],
      related=["viz.histogram", "viz.violin", "viz.kde2d"]),
    V("bar", [("viz.bar(values, labels=None, mode=\"grouped\", horizontal=False)", "a bar chart.")],
      "Bar chart: grouped, stacked or normalized, vertical or horizontal.",
      ["fig = viz.bar([3, 5, 2], labels=['a', 'b', 'c'])\nlen(fig.spec.to_dict()['scene'])",
       "fig = viz.bar([[3, 5, 2], [1, 2, 3]], labels=['a', 'b', 'c'], mode='stacked')\nlen(fig.spec.to_dict()['scene'])"],
      aliases=["BarChart"], details=["`values` is a list, or a list of series for several bars per category. Signed stacks use "
                                    "separate positive and negative baselines."],
      related=["viz.pie", "viz.histogram"]),
    V("pie", [("viz.pie(values, labels=None, donut=0)", "a pie chart (donut: inner radius fraction).")],
      "Pie or donut chart.", ["fig = viz.pie([3, 5, 2], labels=['a', 'b', 'c'])\nlen(fig.spec.to_dict()['scene'])"],
      aliases=["PieChart"], details=["The angle definition is recorded in the specification. Values are nonnegative."],
      related=["viz.bar", "viz.mosaic"]),
    V("box", [("viz.box(groups, labels=None)", "box-and-whisker plots of one or several samples.")],
      "Box plots: interpolated quartiles and Tukey 1.5 IQR whiskers.",
      ["fig = viz.box([[1, 2, 3, 4, 9], [2, 3, 4, 5, 6]])\nlen(fig.spec.to_dict()['scene'])"], aliases=["BoxWhiskerChart"],
      details=["Quartiles use (n - 1) p interpolation; points beyond the whiskers are drawn as outliers."],
      related=["viz.violin", "viz.histogram"]),
    V("graph", [("viz.graph(nodes, edges, positions=None, layout=\"circle\", directed=False)", "a node-link diagram.")],
      "Data graph with stable nodes, edges and weights.",
      ["fig = viz.graph(['a', 'b', 'c'], [('a', 'b'), ('b', 'c')])\nlen(fig.spec.to_dict()['scene'])"],
      aliases=["Graph"],
      details=["Supplied positions or a stable circle layout. This is an ordinary data graph; expression and tensor "
               "diagrams are `viz.expression_graph` and `viz.tensor_network`."],
      related=["viz.tree", "viz.sankey", "viz.chord"]),
    V("tree", [("viz.tree(edges, root=None, labels=None)", "a rooted tree layout.")],
      "A rooted acyclic tree (validated).", ["fig = viz.tree([('r', 'a'), ('r', 'b')], root='r')\nlen(fig.spec.to_dict()['scene'])"],
      related=["viz.graph", "viz.dendrogram"]),
    V("surface", [("viz.surface(f, x=(lo, hi), y=(lo, hi), resolution=32)", "the surface z = f(x, y).")],
      "Surface plot of a function of two variables.",
      ["fig = viz.surface(sin(x)*cos(y), x=(-3, 3), y=(-3, 3))\n" + KIND3,
       "fig = viz.surface(sin(a*x)*cos(y), parameters={a: viz.slider(1, 3, value=1)}, resolution=24)\n" + KIND3],
      aliases=["Plot3D"],
      details=["Sampled locally; nonfinite and guard-crossing cells remain gaps. `variable_x`, `variable_y` name the "
               "variables when symbols are ambiguous. Script: `plot3d`. Lights, camera and clipping: `light3d`, `camera3d`, "
               "`clip_plane`."],
      related=["plot3d", "viz.parametric_surface", "viz.graphics3d"]),
    V("parametric3d", [("viz.parametric3d([fx, fy, fz], t=(t, lo, hi), resolution=256)", "the space curve."),
                       ("viz.parametric3d([fx, fy, fz], variable=t)", "with the default range 0 to 2 pi.")],
      "A parametric space curve.",
      ["fig = viz.parametric3d([cos(t), sin(t), t], t=(t, 0, 6))\n" + KIND3,
       "fig = viz.parametric3d([cos(t), sin(t), t], variable=t)\n" + KIND3], aliases=["ParametricPlot3D"],
      details=["The range is `t=(lo, hi)` when the parameter is the free symbol named `t`, `t=(symbol, lo, hi)` for another symbol, "
               "or `variable=symbol` with the default range 0 to 2 pi. Surfaces: `viz.parametric_surface`."],
      related=["viz.parametric_surface", "viz.line3d", "viz.surface"]),
    V("parametric_surface", [("viz.parametric_surface([fx, fy, fz], u=(lo, hi), v=(lo, hi))", "the surface (fx, fy, fz)(u, v).")],
      "A parametric surface from three expressions of two variables.",
      ["fig = viz.parametric_surface([cos(u)*sin(v), sin(u)*sin(v), cos(v)], u=(0, 2*pi), v=(0, pi))\n" + KIND3],
      aliases=["ParametricPlot3D"], details=["Variable symbols are found by `variable_u`/`variable_v` when needed; the same Mathematica name "
                                             "also covers `viz.parametric3d`."],
      related=["viz.parametric3d", "viz.surface"]),
    V("mesh", [("viz.mesh(vertices, faces, ids=None)", "an indexed triangle mesh.")],
      "A triangle mesh from supplied vertices and faces.",
      ["fig = viz.mesh([(0, 0, 0), (1, 0, 0), (0, 1, 0)], [(0, 1, 2)])\n" + KIND3],
      details=["Faces are triples of distinct valid vertex indices; optional `ids` identify faces for picking."],
      related=["viz.list_plot3d", "viz.surface"]),
    V("list_plot3d", [("viz.list_plot3d(points, ids=None)", "supplied 3D points with stable row identities.")],
      "A 3D point cloud.", ["fig = viz.list_plot3d([(0, 0, 0), (1, 0, 1), (0, 1, 2)])\n" + KIND3], aliases=["ListPlot3D"],
      related=["viz.mesh", "viz.point3d"]),
    V("implicit_plot3d", [("viz.implicit_plot3d(f, level=0, x=(lo, hi), y=(lo, hi), z=(lo, hi))", "the surface f(x, y, z) = level.")],
      "Implicit surface by bounded marching tetrahedra.",
      ["fig = viz.implicit_plot3d(x*x + y*y + z*z - 1, x=(-2, 2), y=(-2, 2), z=(-2, 2))\n" + KIND3],
      aliases=["ContourPlot3D"],
      details=[RANGES3, "The surface is sampled: no topology guarantee. Cut it with `viz.clip_plane`."],
      related=["viz.implicit", "viz.slice_plot", "viz.volume_plot"]),
    V("slice_plot", [("viz.slice_plot(f, x=(lo, hi), y=(lo, hi), z=(lo, hi))", "f(x, y, z) on a plane through the box.")],
      "Scalar field on an arbitrary plane, with an explicit color scale.",
      ["fig = viz.slice_plot(x + y + z, x=(-1, 1), y=(-1, 1), z=(-1, 1))\n" + KIND3],
      aliases=["SliceDensityPlot3D"], details=[RANGES3, "Plane position and orientation are edited in the viewer (View, Fields & sections)."],
      related=["viz.volume_plot", "viz.list_slice_plot"]),
    V("volume_plot", [("viz.volume_plot(f, x=(lo, hi), y=(lo, hi), z=(lo, hi))", "a ray-marched volume of f(x, y, z).")],
      "Volume rendering: maximum-intensity projection or isosurface ray marching (WebGL2).",
      ["fig = viz.volume_plot(x*x + y*y + z*z, x=(-1, 1), y=(-1, 1), z=(-1, 1))\n" + KIND3,
       "fig = viz.volume_plot(x*x + y*y + z*z, x=(-1, 1), y=(-1, 1), z=(-1, 1))\n"
       "[n['mode'] for n in fig.spec.to_dict()['three']['nodes']]"],
      details=[RANGES3, "`mip` is a maximum-intensity projection, `iso` shows the first threshold crossing. Without WebGL, and in "
               "vector SVG/PDF, the volume appears as three orthogonal slices labeled as a preview."],
      related=["viz.slice_plot", "viz.list_volume_plot"]),
    V("vector_plot3d", [("viz.vector_plot3d([u, v, w], x=(lo, hi), y=(lo, hi), z=(lo, hi))", "arrows of a 3D field on a lattice.")],
      "3D vector field plot.", ["fig = viz.vector_plot3d([-y, x, 1 + 0*z], x=(-1, 1), y=(-1, 1), z=(-1, 1))\n" + KIND3],
      aliases=["VectorPlot3D"], details=[RANGES3], related=["viz.stream_plot3d", "viz.vector"]),
    V("stream_plot3d", [("viz.stream_plot3d([u, v, w], x=(lo, hi), y=(lo, hi), z=(lo, hi))", "streamlines of a 3D field.")],
      "3D streamlines: forward fixed-step RK4 trajectories.",
      ["fig = viz.stream_plot3d([-y, x, 1 + 0*z], x=(-1, 1), y=(-1, 1), z=(-1, 1))\n" + KIND3],
      aliases=["StreamPlot3D"], details=[RANGES3], related=["viz.vector_plot3d", "viz.stream"]),
    V("graphics", [("viz.graphics(primitives, x=(-1, 1), y=(-1, 1), aspect=\"equal\")", "a 2D scene from primitives.")],
      "A standalone 2D scene of geometric primitives and text.",
      ["scene = viz.graphics([viz.circle((0, 0), 1, stroke='#3067c9'), viz.point((0, 0))], x=(-2, 2), y=(-2, 2))\n"
       "[s['kind'] for s in scene.spec.to_dict()['scene']]"],
      aliases=["Graphics"],
      details=["Primitives (`point`, `line`, `arrow`, `polygon`, `rectangle`, `circle`, `ellipse`, `disk`, `bezier`, `path`, `text`, "
               "`annotation`, `image`, `group`) are immutable values; reusing one makes distinct instances. Common options: "
               "`name`, `id`, `metadata`, `style=viz.style(...)`, `transform=`, `clip=`, `coordinates='data'|'panel'|'pixel'`. "
               "Bounds: 512 nodes, depth 16, 16 384 coordinates, 1 MB.",
               "`fig.with_primitives(...)` adds annotations to a curve figure without changing it."],
      related=["viz.graphics3d", "viz.group", "viz.annotation", "viz.style"]),
    V("graphics3d", [("viz.graphics3d(primitives, camera=None, lights=...)", "a 3D scene from primitives.")],
      "A standalone 3D scene of solids, lines, points and text.",
      ["scene = viz.graphics3d([viz.sphere((0, 0, 0), 1), viz.cuboid()])\n[n['kind'] for n in scene.spec.to_dict()['three']['nodes']]"],
      aliases=["Graphics3D"],
      details=["3D primitives: `point3d`, `line3d`, `arrow3d`, `sphere`, `cuboid`, `cylinder`, `cone`, `polygon3d`, `text3d`, `mesh`, "
               "`group3d`; `camera3d`, `light3d`, `clip_plane` configure the view. Transforms `translate3d`, `rotate3d`, "
               "`scale3d` compose with `@` (rightmost first)."],
      related=["viz.graphics", "viz.surface", "viz.camera3d"]),
    V("grid", [("viz.grid(figures, columns=None, sharex=False, sharey=False, names=None, ...)", "a document of figures in a grid.")],
      "Arrange figures in a grid; shared controls, linked axes, shared legend.",
      ["a = viz.plot(sin(x), x=(0, 6))\nb = viz.plot(cos(x), x=(0, 6))\nfig = viz.grid([a, b], sharex=True)\nd = fig.spec.to_dict()\n"
       "(d['schema'], len(d['panels']), d['links'])"],
      aliases=["GraphicsGrid"],
      details=["`figures` is a flat list or rectangular rows (`None` is an empty cell). `sharex`/`sharey` accept `True`, `False`, `'row'`, "
               "`'column'`. Compatible parameters share one control (by symbol identity); `legend` is `'shared'`, `'panel'` or "
               "`'none'`; `colorbars` takes up to four `viz.colorbar` declarations. At most 16 panels of at least 240 x 200. "
               "Script: `gridPlot`."],
      related=["gridPlot", "viz.overlay", "viz.inset", "viz.colorbar"]),
    V("overlay", [("viz.overlay(fig1, fig2, ..., shared_parameters=True, variable=\"position\")", "figures in one coordinate system.")],
      "Overlay leaf figures without changing their sources.",
      ["a = viz.plot(sin(x), x=(0, 6))\nb = viz.plot(cos(x), x=(0, 6))\nfig = viz.overlay(a, b)\nd = fig.spec.to_dict()\n(d['schema'], len(d['layers']))"],
      details=["Variables bind by position (`variable='identity'` requires the same symbol). At most eight curves; scene and curve ids "
               "are namespaced. Mathematica: `Show` (not aliased). Script: `overlayPlot`."],
      related=["overlayPlot", "viz.grid", "viz.inset"]),
    V("inset", [("viz.inset(base, detail, bounds=(.55, .08, .4, .55))", "a detail figure inside the base plot area.")],
      "Place a second figure with its own camera inside a plot.",
      ["a = viz.plot(sin(x), x=(0, 6))\nfig = viz.inset(a, viz.plot(sin(x), x=(0, 1)))\nlen(fig.spec.to_dict()['panels'])"],
      aliases=["Inset"],
      details=["`bounds=(left, bottom, width, height)` are fractions of the base plot rectangle. The inset is an opaque obstacle for "
               "label placement; compact panels need 160 x 140 pixels."],
      related=["viz.grid", "viz.overlay"]),
    V("animate", [("viz.animate(parameter, seconds=4, loop=True)", "a parameter sweep, started by the viewer's Play button.")],
      "Declare an animation over a bounded parameter (used by `fig.interact`).",
      ["viz.animate(a, seconds=2)"],
      aliases=["Animate"],
      details=["Numeric ranges are swept linearly; discrete selectors step through their choices. Playback starts only on the user's "
               "request and waits for the previous frame to render, skipping frames when it is heavy. Pass it to "
               "`fig.interact(animation=...)`."],
      related=["slider", "viz.selector", "explore"]),
    V("selector", [("viz.selector(values, labels=None, value=None)", "a finite numeric choice control.")],
      "A selector: a discrete numeric parameter with optional labels.",
      ["viz.selector([1, 2, 4], labels=['one', 'two', 'four'])"],
      details=["Used like `viz.slider` in `parameters={a: viz.selector(...)}`. The default value is the first."],
      related=["slider", "viz.animate"]),
    V("locator", [("viz.locator(x, y, name=\"Locator\")", "a draggable handle bound to two bounded parameters.")],
      "A locator: a draggable point controlling two existing parameters.",
      ["p, q = symbols('p q')\nviz.locator(p, q, name='source')"], aliases=["Locator"],
      details=["Both symbols must be parameters with `viz.slider` bounds in the figure. Add it with `fig.interact(locators=[...])`. "
               "At most 8 locators and 16 probes per panel."],
      related=["viz.probe", "slider"]),
    V("colorbar", [("viz.colorbar(minimum, maximum, label=\"\", colors=(...), panels=())", "a continuous color mapping declaration.")],
      "Declare a continuous scalar color mapping shared by panels of a grid.",
      ["viz.colorbar(-1, 1, label='u', colors=('#3067c9', '#f7f9fc', '#b94d31'))"], aliases=["BarLegend"],
      details=["Passed as `colorbars=[...]` to `viz.grid`; `panels=['panel:0']` scopes it. It describes the caller's mapping and does not "
               "infer values from line colors. At most four per document."],
      related=["viz.grid", "viz.density"]),
    V("expression_graph", [("viz.expression_graph(expr, max_nodes=256)", "the hash-consed expression DAG.")],
      "Expression DAG diagram with exact argument slots and source paths.",
      ["fig = viz.expression_graph(sin(x)**2 + cos(x))\nfig.spec.to_dict()['schema']"],
      details=["Script: `expressionGraph`. `viz.diagram_source(fig)` restores the expression."],
      related=["expressionGraph", "viz.tensor_network", "viz.diagram_source"]),
    V("tensor_network", [("viz.tensor_network(expr, canonical=False, symmetry=None)", "a typed tensor network diagram."),
                         ("viz.tensor_network(expr, canonical=True)", "with a prepared core canonical form."),
                         ("viz.tensor_network(expr, symmetry=(term, factor))", "a declared slot permutation, with its sign.")],
      "Typed port graph of an abstract-index tensor expression.",
      ["from wolfsymb.tensor import index_space, tensor_head\nL = index_space('L', dim=4)\na, b = L.indices('a b')\n"
       "T = tensor_head('T', [L, L])\nV = tensor_head('V', [L])\nfig = viz.tensor_network(T(a, -b) * V(b))\nfig.spec.to_dict()['schema']"],
      details=["Each factor keeps its slots, index spaces, variance and contraction binding; edges join specific ports through a "
               "term-local binding, never by printed name. Script: `tensorNetwork`. At most 16 displayed terms."],
      related=["tensorNetwork", "viz.expression_graph", "viz.rewrite_step"]),
    V("large_list_plot", [("viz.large_list_plot(points, mode=\"scatter\")", "up to 200 000 finite pairs, packed.")],
      "Packed large data with semantic zoom.",
      ["fig = viz.large_list_plot([(i, i*i) for i in range(50)], mode='line')\nlen(viz.unpack_data(fig))"],
      details=["Buffers are float64, little-endian, base64 with shape and SHA-256, validated in Python and the browser. The overview "
               "keeps the first, last, minimum and maximum rows per pixel bin; zooming refines to the original rows when at most "
               "2000 remain. Line x values must be nondecreasing. `viz.unpack_data` recovers the original rows."],
      related=["viz.large_heatmap", "viz.unpack_data", "viz.list_plot"]),
]

# Names documented elsewhere in this file (Python exports and combined script pages)
SPECIAL_VIZ = {"plot", "explore", "slider", "sample_plot", "enclosure_plot"}
# HG6 hypergeometric visual analysis: documented in hypergeom_visual.py
SPECIAL_VIZ |= {"hyper_complex_plot", "hyper_plot", "hyper_path", "hyper_plane", "hyper_path_values", "hyper_certainty",
                "hyper_monodromy_figure", "hyper_sheets", "hyper_riemann", "hyper_explorer", "appell_f1_slice"}

HAND.append(V(
    "Figure",
    [("viz.Figure(spec)", "an immutable figure: a VisualSpec plus methods to view, save and compose it."),
     ("fig.save(path)", "write .html, .json, .svg (Node), .pdf or .png (CairoSVG)."),
     ("fig.show()", "open a temporary offline HTML page in the default browser."),
     ("fig.publish(directory, width_mm=None)", "write a publication bundle (HTML, JSON, SVG, manifest)."),
     ("fig.to_html() | fig.to_json() | fig.to_svg()", "the page, the canonical specification, the vector image as text."),
     ("viz.Figure.from_json(text)", "the figure of a saved specification."),
     ("fig.spec.to_dict()", "a copy of the specification as a dictionary (schema, domain, inputs, layers/plots/scene/three, provenance)."),
     ("fig.diagnostics()", "samples, exclusions, unresolved intervals, warnings, rasterized layers, label layout."),
     ("fig.with_primitives(*primitives)", "a new figure with annotations added; the original is unchanged."),
     ("fig.interact(locators=(), probes=(), selection_group=None, animation=None)", "a new figure with portable interaction declarations.")],
    "A figure value returned by every plotting function.",
    {"Basic examples": ["fig = viz.plot(sin(x), x=(0, 6))\nfig",
                        "d = fig.spec.to_dict()\n(d['schema'], d['domain'], len(d['layers']))",
                        "fig.diagnostics()['layers'][0]['warnings']"],
     "Scope": ["g = viz.Figure.from_json(fig.to_json())\ng.spec.to_json() == fig.spec.to_json()",
               "marked = fig.with_primitives(viz.point((0, 0), name='zero'))\n"
               "[s['kind'] for s in marked.spec.to_dict()['scene']], fig.spec.to_dict()['layers'] == marked.spec.to_dict()['layers']",
               "sorted(fig.mimebundle())",
               "import os, tempfile\nd = tempfile.mkdtemp()\nfig.save(d + '/f.json')\nos.listdir(d)"],
     "Properties and relations": ["# The schema depends on the kind of figure: v1 curves, v2 scenes, v3 documents (grid, inset), "
                                  "v4 scientific leaves, v5 3D.",
                                  "[viz.plot(sin(x), x=(0, 1)).spec.to_dict()['schema'], viz.graphics([viz.point((0, 0))]).spec.to_dict()['schema'],\n"
                                  " viz.grid([fig, fig]).spec.to_dict()['schema'], viz.histogram([1, 2]).spec.to_dict()['schema'],\n"
                                  " viz.surface(x*x, x=(0, 1), y=(0, 1)).spec.to_dict()['schema']]"]},
    details=["Figures are immutable values; saving needs no kernel. `.html` (about 1.7 MB) embeds the renderer, the data and math "
             "glyphs and works offline; `.svg` keeps curves and math as vector paths and records a source manifest in its metadata; "
             "`.pdf`/`.png` need the optional `wolfsymb[viz-export]` extra and write a companion `.manifest.json`.",
             "In a notebook a figure displays through the MIME bundle `application/vnd.wolfsymb.visual+json` (with an HTML and a "
             "plain-text fallback). The echo `Figure(schema, WxH, hash)` is the same in scripts.",
             "Specifications are bounded: 1 MB, 512 scene nodes, 16 panels per document, 32 scientific layers per leaf."],
    related=["plot", "viz.grid", "viz.graphics", "viz.VisualSpec"]))

# ---------------------------------------------------------------------------------------------- generated pages

_F2 = "d = fig.spec.to_dict()\n[(p['kind'], p['mode']) for p in d['plots']]"
_F3 = "[n['kind'] for n in fig.spec.to_dict()['three']['nodes']]"
_FS = "len(fig.spec.to_dict()['scene'])"
_P = "[(0, 0, 0), (1, 0, 1), (0, 1, 2), (1, 1, 3)]"
_PTS = "[(0, 0), (1, 1), (2, 1), (3, 3), (1, 2)]"
_G3 = "[[[0, 1], [1, 2]], [[1, 2], [2, 3]]]"


def _prim2(call):
    return f"[s['kind'] for s in viz.graphics([{call}], x=(-2, 2), y=(-2, 2)).spec.to_dict()['scene']]"


def _prim3(call):
    return f"[n['kind'] for n in viz.graphics3d([{call}]).spec.to_dict()['three']['nodes']]"


# name -> (summary, example code or None, Mathematica aliases)
_GEN = {
    # classes and values
    "Slider": ("A bounded numeric control value (minimum, maximum, value, step); made by `slider`.", "viz.Slider(0, 1, 0.5, None)", []),
    "VisualSpec": ("The immutable canonical JSON value of a figure; `to_dict()` returns a copy, `to_json()` the text.",
                   "viz.plot(sin(x), x=(0, 1)).spec.to_json()[:40]", []),
    "Primitive": ("An immutable 2D scene primitive: the value of `point`, `line`, `circle`, `text`, `group`, ...",
                  "p = viz.circle((0, 0), 1, stroke='#b94d31')\nq = p.with_style(width=2).transformed(viz.translate(1, 0))\n"
                  "q.to_dict()['kind'], q.to_dict()['style'], q.to_dict()['transform'], p.to_dict()['style']", []),
    "Style": ("A partial drawing style (stroke, fill, width, opacity, dash, ...); unspecified properties inherit from the group.",
              "viz.style(stroke='#b94d31', width=2).width", []),
    "Transform": ("An SVG-style affine matrix (a, b, c, d, e, f); `A @ B` applies B first.",
                  "(viz.translate(1, 2) @ viz.scale(2)).matrix", []),
    "ColorBar": ("A declared continuous scalar color mapping; the value of `colorbar`.",
                 "viz.colorbar(0, 1, label=r'|f|').to_dict()", []),
    "Condition": ("A native predicate node (`op`, `args`) built by `lt`, `le`, `gt`, `ge`, `eq`; combine with `&`, `|`, `~`.",
                  "c = viz.lt(x, 1) & viz.gt(x, -1)\nc.op, len(c.args)", []),
    "Selector": ("A finite numeric choice control (values, optional labels); the value of `selector`.",
                 "s = viz.selector([1, 2, 4], labels=['one', 'two', 'four'])\ns.minimum, s.maximum, s.value, [c['label'] for c in s.choices]", []),
    "Transform3D": ("A row-major 4 x 4 affine matrix for 3D groups; `A @ B` applies B first.",
                    "(viz.translate3d(1, 0, 0) @ viz.scale3d(2)).matrix[:4]", []),
    "Primitive3D": ("An immutable 3D scene primitive: the value of `point3d`, `sphere`, `cuboid`, `group3d`, ...",
                    "s = viz.sphere((0, 0, 0), 2, color='#b94d31')\nd = s.to_dict()\nd['kind'], d['radius'], d['style']['color']", []),
    "ContinuationAdapter": ("A bounded declarative differential system for complex continuation, never a Python callback.",
                            "a = viz.hpl_continuation([0, 1])\nd = a.to_dict()\nd['kind'], d['letters'], d['base'], d['seed']['backend']", []),
    "DiagramStep": ("One recorded step of a rewrite comparison or proof history; the value of `rewrite_step`.",
                    "step = viz.rewrite_step((x + 1)**2, expand((x + 1)**2), action={'op': 'expand', 'path': []})\n"
                    "d = step.to_dict()\nd['rule'], d['check']['status'], d['check']['checker']", []),
    # style, transforms
    "style": ("A `Style` value: stroke, fill, width, opacity, dash, linecap, linejoin, size, font_size.",
              "viz.style(stroke='#b94d31', width=2, dash=(4, 2)).stroke", []),
    "translate": ("A `Transform` translating by (x, y).", "viz.translate(1, 2).matrix", []),
    "rotate": ("A `Transform` rotating by an angle in radians, counterclockwise.", "viz.rotate(0).matrix", []),
    "scale": ("A `Transform` scaling by x (and y; default y = x).", "viz.scale(2).matrix", []),
    # 2D primitives
    "point": ("A point marker (size is the marker radius).", _prim2("viz.point((0, 0))"), ["Point"]),
    "line": ("An open polyline through the points.", _prim2("viz.line([(0, 0), (1, 1)])"), ["Line"]),
    "arrow": ("A line with a filled arrowhead.", _prim2("viz.arrow((0, 0), (1, 1))"), ["Arrow"]),
    "polygon": ("A closed polygon, optionally filled.", _prim2("viz.polygon([(0, 0), (1, 0), (0, 1)])"), ["Polygon"]),
    "rectangle": ("A rectangle from two opposite corners.", _prim2("viz.rectangle((0, 0), (2, 1))"), ["Rectangle"]),
    "circle": ("An exact circle (the boundary).", _prim2("viz.circle((0, 0), 1)"), ["Circle"]),
    "ellipse": ("An exact ellipse with radii (rx, ry); shear and reflection by transform are supported.",
                _prim2("viz.ellipse((0, 0), (2, 1))"), []),
    "disk": ("A filled disk (the interior of a circle) with a center and a radius.", _prim2("viz.disk((0, 0), 1)"), ["Disk"]),
    "path": ("A path of typed commands M, L, Q, C, Z (raw SVG path strings are refused).",
             _prim2("viz.path([('M', 0, 0), ('L', 1, 1), ('Z',)])"), []),
    "bezier": ("A quadratic (3 points) or cubic (4 points) Bezier curve.", _prim2("viz.bezier([(0, 0), (1, 2), (2, 0)])"), ["BezierCurve"]),
    "text": ("Text at a position; `math=True` typesets LaTeX as vector paths.", _prim2("viz.text(r'\\alpha_1', (0, 0))"), ["Text"]),
    "annotation": ("A label and its arrow placed together; the arrow stays aimed at the target.",
                   _prim2("viz.annotation('zero', (0, 0), position=(1, 1))"), []),
    "image": ("An embedded local raster (PNG, JPEG or WebP bytes or path) stretched to an extent; at most 250 KB.",
              "import struct, zlib\n"
              "def chunk(tag, data):\n    return struct.pack('>I', len(data)) + tag + data + struct.pack('>I', zlib.crc32(tag + data))\n"
              "png = (b'\\x89PNG\\r\\n\\x1a\\n' + chunk(b'IHDR', struct.pack('>IIBBBBB', 2, 2, 8, 2, 0, 0, 0))\n"
              "       + chunk(b'IDAT', zlib.compress((b'\\x00' + b'\\xff\\x00\\x00' * 2) * 2)) + chunk(b'IEND', b''))  # a 2 x 2 red PNG\n"
              "im = viz.image(png, (0, 0), (1, 1))\n" + _prim2("im") + ", im.to_dict()['data'][:22]", []),
    "group": ("A group of primitives sharing style, transform and clip.",
              _prim2("viz.group([viz.point((0, 0)), viz.circle((0, 0), 1)], transform=viz.translate(1, 0))"), []),
    # series
    "bubble": ("Bubble chart: rows (x, y, size) with radius proportional to the square root of the size.",
               "fig = viz.bubble([(0, 1, 3), (1, 2, 5)])\n" + _F2, []),
    "list_polar": ("Polar plot of supplied (angle, radius) data; `degrees=True` for degrees.",
                   "fig = viz.list_polar([(0, 1), (1.5, 2)])\n" + _F2, ["ListPolarPlot"]),
    "complex_list": ("Supplied complex numbers as points in the plane (`joined=True` connects them).",
                     "fig = viz.complex_list([1 + 2j, 2 - 1j])\n" + _F2, ["ComplexListPlot"]),
    "complex_parametric": ("The image of a real parameter interval under a complex expression, as a plane curve.",
                           "fig = viz.complex_parametric(exp(I*t), t=(t, 0, 6))\n" + _F2, []),
    "stacked_area": ("Stacked areas of equal-length nonnegative series (`normalize=True` for column fractions).",
                     "fig = viz.stacked_area([[1, 2, 3], [2, 1, 2]])\n" + _F2.replace("p['kind'], p['mode']", "p['kind'], p['mode']"), []),
    "stacked_curves": ("Cumulative analytic ribbons of several expressions, resampled from the retained programs.",
                       "fig = viz.stacked_curves([x, x*x], x=(0, 2))\n" + _F2, []),
    # predicates
    "lt": ("The native predicate a < b, for `region`, masks and piecewise.", "viz.lt(x, 1).op", []),
    "le": ("The native predicate a <= b.", "viz.le(x, 1).op", []),
    "gt": ("The native predicate a > b.", "viz.gt(x, 1).op", []),
    "ge": ("The native predicate a >= b.", "viz.ge(x, 1).op", []),
    "eq": ("The native predicate a == b.", "viz.eq(x, 1).op", []),
    # flow
    "stream_density": ("Stream-density view of a planar field: the speed raster with trajectories on top.",
                       "fig = viz.stream_density([-y, x], x=(-2, 2), y=(-2, 2))\n" + _F2, []),
    "lic": ("Line integral convolution of a planar field (deterministic seeded noise, 24 steps).",
            "fig = viz.lic([-y, x], x=(-2, 2), y=(-2, 2))\n" + _F2, []),
    "vector_data": ("Vector or stream view of a supplied field on a rectangular grid with explicit node coordinates (`mode=`).",
                    "fig = viz.vector_data([0, 1], [0, 1], [[1, 1], [1, 1]], [[0, 0], [1, 1]])\n" + _F2, ["ListVectorPlot"]),
    # complex
    "complex_density": ("A real component (`re`, `im`, `abs`, `logabs`, `arg`) of a complex function as a density plot.",
                        "fig = viz.complex_density(z*z, x=(-2, 2), y=(-2, 2), component='re')\n" + _F2, []),
    "complex_contour": ("Contours of a component of a complex function.",
                        "fig = viz.complex_contour(z*z, x=(-2, 2), y=(-2, 2), component='re')\n" + _F2, []),
    "complex_grid": ("The image of the rectangular coordinate grid under a complex function.",
                     "fig = viz.complex_grid(z*z, x=(-2, 2), y=(-2, 2))\n" + _F2, []),
    "complex_heatmap": ("Domain coloring of a supplied grid of complex numbers.",
                        "fig = viz.complex_heatmap([[1 + 1j, 2], [3, 4j]])\n" + _F2, []),
    "complex_lab": ("An offline laboratory for branch cuts: draggable path, independent log/power sheets, linked value views.",
                    "fig = viz.complex_lab(log(z))\nfig.spec.to_dict()['schema']", []),
    "gpl_continuation": ("Seed G(a1, ..., an; z) and every suffix with the core ball evaluator for continuation along a path.", None, []),
    "hpl_continuation": ("The same for HPL a-notation letters (-1, 0, 1), using H(w) = (-1)^count(1) G(w).", None, []),
    # grids and fields from data
    "sparsity": ("Nonzero pattern of a matrix.", "fig = viz.sparsity([[1, 0], [0, 1]])\n" + _F2, []),
    "categorical_heatmap": ("Heatmap of category names with explicit order and palette.",
                            "fig = viz.categorical_heatmap([['a', 'b'], ['b', 'a']])\n" + _F2, []),
    "list_contourf": ("Filled contours of a supplied scalar grid.", "fig = viz.list_contourf([[0, 1, 2], [1, 2, 3], [2, 3, 4]])\n" + _F2, []),
    "triangulation": ("Triangle-mesh view of (x, y, value) vertices; `mode=` is tripcolor, tricontour or tricontourf.",
                      "fig = viz.triangulation(" + _P + ")\n" + _F2, []),
    "tripcolor": ("Colors triangles of (x, y, value) vertices (supplied triangles or Delaunay, at most 500 points).",
                  "fig = viz.tripcolor(" + _P + ")\n" + _F2, []),
    "tricontour": ("Contour lines on a triangle mesh.", "fig = viz.tricontour(" + _P + ")\n" + _F2, []),
    "tricontourf": ("Filled contours on a triangle mesh.", "fig = viz.tricontourf(" + _P + ")\n" + _F2, []),
    # statistics
    "ecdf": ("Empirical cumulative distribution: a right-continuous weighted step function.",
             "fig = viz.ecdf([1, 2, 2, 3])\n" + _F2, []),
    "survival": ("Empirical survival function, `ecdf(..., survival=True)`.", "fig = viz.survival([1, 2, 2, 3])\n" + _F2, []),
    "rug": ("Tick marks of the sample values along an axis.", "fig = viz.rug([1, 2, 2, 3])\n" + _FS, []),
    "violin": ("Violin plots: a Gaussian kernel density per group, with the kernel and bandwidth recorded.",
               "fig = viz.violin([[1, 2, 3, 4, 5], [2, 3, 4]])\n" + _FS, []),
    "quantile": ("Quantile plot: sorted values against (i + 1/2)/n.", "fig = viz.quantile([1, 2, 2, 3])\n" + _F2, ["QuantilePlot"]),
    "qq": ("Quantile-quantile plot against a reference sample or a standard normal model.", "fig = viz.qq([1, 2, 2, 3, 5])\n" + _F2, []),
    "pp": ("Probability-probability plot against a reference sample or a standard normal model.", "fig = viz.pp([1, 2, 2, 3, 5])\n" + _F2, []),
    "residual": ("Residual plot: observed minus predicted against predicted.",
                 "fig = viz.residual([1, 2, 3], [1.1, 1.9, 3.2])\n" + _F2, []),
    "covariance_ellipse": ("The sample covariance ellipse of points at `sigma` standard deviations.",
                           "fig = viz.covariance_ellipse(" + _PTS + ")\n" + _F2, []),
    "histogram2d": ("Two-dimensional histogram of points; counts are checked to be conserved.",
                    "fig = viz.histogram2d(" + _PTS + ", bins=2)\n" + _F2, []),
    "density_histogram": ("Two-dimensional histogram normalized to a density.",
                          "fig = viz.density_histogram(" + _PTS + ", bins=2)\n" + _F2, ["DensityHistogram"]),
    "hexbin": ("Hexagonal binning of points.", "fig = viz.hexbin(" + _PTS + ")\n" + _FS, []),
    "kde2d": ("Two-dimensional Gaussian kernel density estimate (`contours=True` for contour lines).",
              "fig = viz.kde2d(" + _PTS + ")\n" + _F2, []),
    "joint_plot": ("A scatter plot with the two marginal histograms, as a grid document.",
                   "fig = viz.joint_plot(" + _PTS + ")\nlen(fig.spec.to_dict()['panels'])", []),
    "correlation": ("Correlation matrix of equal-length columns; constant columns are masked.",
                    "fig = viz.correlation([[1, 2, 3, 4], [2, 1, 4, 3]])\n" + _F2, []),
    "mosaic": ("Mosaic plot of a nonnegative contingency table (areas are proportional to the counts).",
               "fig = viz.mosaic([[3, 1], [2, 4]])\n" + _FS, []),
    # time, coordinates, relations, spatial
    "time_series": ("Values against Unix-second times; naive dates use an explicit timezone (UTC by default).",
                    "fig = viz.time_series([(1700000000, 1), (1700086400, 2)])\n" + _F2, ["DateListPlot"]),
    "timeline": ("Events (label, start, end[, lane]) as bars on a time axis.",
                 "fig = viz.timeline([('a', 0, 1), ('b', 1, 3)])\n" + _FS, ["TimelinePlot"]),
    "ohlc": ("Open-high-low-close bars or candlesticks (1 to 128 rows (time, open, high, low, close)).",
             "fig = viz.ohlc([(0, 1, 2, 0.5, 1.5), (1, 1.5, 2.5, 1, 2)])\n" + _FS, []),
    "calendar_heatmap": ("A year of daily values on a Monday-first Gregorian calendar grid.",
                         "fig = viz.calendar_heatmap({'2024-01-02': 1}, year=2024)\n" + _FS, []),
    "ternary": ("Points in a ternary diagram (nonnegative triples normalized to sum 1).",
                "fig = viz.ternary([(1, 1, 1), (2, 1, 1)])\n" + _FS, ["TernaryListPlot"]),
    "radar": ("Radar chart of rows over axes with explicit ranges.", "fig = viz.radar([[1, 2, 3], [2, 3, 1]])\n" + _FS, []),
    "parallel": ("Parallel-coordinates plot of rows over axes with explicit ranges.",
                 "fig = viz.parallel([[1, 2, 3], [2, 3, 1]])\n" + _FS, []),
    "smith": ("Smith chart of impedances, Gamma = (z/Z0 - 1)/(z/Z0 + 1) with an explicit positive reference.",
              "fig = viz.smith([1 + 1j, 2 - 1j])\n" + _FS, ["SmithChart"]),
    "dendrogram": ("Dendrogram of ascending linkage rows (a, b, distance, size).",
                   "fig = viz.dendrogram([(0, 1, 1.0, 2), (2, 3, 2.0, 3)])\n" + _FS, ["Dendrogram"]),
    "sankey": ("Sankey diagram of a weighted acyclic flow; internal nodes must conserve the supplied flow.",
               "fig = viz.sankey([('a', 'b', 2), ('b', 'c', 2)])\n" + _FS, []),
    "chord": ("Chord diagram of a symmetric nonnegative matrix.", "fig = viz.chord([[0, 1], [1, 0]])\n" + _FS, []),
    "project": ("Project a point: `identity`, `equirectangular` (degrees) or `mercator` (Web Mercator metres; `inverse=True` reverses).",
                "tuple(round(v, 1) for v in viz.project((10, 20), 'mercator')), viz.project((10, 20), 'identity')", []),
    "spatial": ("Supplied GeoJSON (points, lines, polygons with holes) as a plane drawing; no tiles or geocoding.", None, []),
    "choropleth": ("Spatial polygons colored by values keyed by feature id or by a property name.", None, []),
    # interaction
    "probe": ("A pinned data coordinate (x, y); its values are recomputed from the local program.",
              "viz.probe(1, 0)", []),
    # 3D
    "light3d": ("An ambient, directional or point light in normalized scene units.",
                "viz.light3d('point', position=(1, 1, 1))['kind']", []),
    "translate3d": ("A `Transform3D` translating by (x, y, z).", "viz.translate3d(1, 0, 0).matrix[:4]", []),
    "rotate3d": ("A `Transform3D` rotating by an angle (radians) about an axis (default z).", "viz.rotate3d(0).matrix[:4]", []),
    "scale3d": ("A `Transform3D` scaling by x (and y, z; default all equal).", "viz.scale3d(2).matrix[:4]", []),
    "camera3d": ("A typed perspective or orthographic camera (position, target, up, zoom, fov), in normalized scene units.",
                 "viz.camera3d(projection='orthographic')['projection']", []),
    "point3d": ("A point marker at a 3D position (size and color through the style options).", _prim3("viz.point3d((0, 0, 0))"), []),
    "line3d": ("A 3D polyline through a list of points, drawn with a screen-width stroke.", _prim3("viz.line3d([(0, 0, 0), (1, 1, 1)])"), []),
    "arrow3d": ("A line shaft with a cone head.", _prim3("viz.arrow3d((0, 0, 0), (1, 1, 1))"), []),
    "sphere": ("A tessellated sphere.", _prim3("viz.sphere((0, 0, 0), 1)"), ["Sphere"]),
    "cuboid": ("A box from two opposite corners.", _prim3("viz.cuboid()"), ["Cuboid"]),
    "cylinder": ("A cylinder between two points.", _prim3("viz.cylinder()"), ["Cylinder"]),
    "cone": ("A cone from base to apex.", _prim3("viz.cone()"), ["Cone"]),
    "polygon3d": ("A planar polygon (boundary triangulation; use `mesh` for explicit triangles).",
                  _prim3("viz.polygon3d([(0, 0, 0), (1, 0, 0), (0, 1, 0)])"), []),
    "text3d": ("Text (plain or TeX) projected from a world-space anchor.", _prim3("viz.text3d('a', (0, 0, 0))"), []),
    "group3d": ("A group of 3D primitives with a hierarchical affine transform and metadata.",
                _prim3("viz.group3d(viz.sphere(), transform=viz.translate3d(1, 0, 0))"), []),
    "clip_plane": ("A clipping/section plane: keeps normal . position >= offset; sections intersect the original mesh.",
                   "viz.clip_plane((1, 0, 0), 0)['offset']", []),
    "list_volume_plot": ("Volume rendering of a supplied uniform grid in [z][y][x] order (`None` marks missing samples).",
                         "fig = viz.list_volume_plot(" + _G3 + ")\n" + _F3, []),
    "list_isosurface": ("Isosurface of a supplied uniform scalar grid at `level`.",
                        "fig = viz.list_isosurface(" + _G3 + ", level=1)\n" + _F3, []),
    "list_slice_plot": ("Slice plane through a supplied uniform scalar grid.",
                        "fig = viz.list_slice_plot(" + _G3 + ")\n" + _F3, ["ListSliceDensityPlot3D"]),
    # algebra and diagrams
    "rewrite_step": ("Record a before/after pair; it is checked only through a supported core operation (tensor certificate or native action replay).", None, []),
    "rewrite_diff": ("A one-step comparison diagram of two expressions.", None, []),
    "proof_history": ("A scrubbable diagram of recorded steps (at most 64).",
                      "s1 = viz.rewrite_step((x + 1)**2, expand((x + 1)**2), action={'op': 'expand', 'path': []})\n"
                      "s2 = viz.rewrite_step(expand((x + 1)**2), (x + 1)**2, rule='factor by hand')\n"
                      "fig = viz.proof_history([s1, s2])\n[(s['rule'], s['check']['status']) for s in fig.spec.to_dict()['algebra']['steps']]", []),
    "strategy_trace": ("Adapt a `simplify(report=True)` trace into a timeline; missing timings stay 'not recorded'.", None, []),
    "diagram_source": ("Restore the exact source expression of a portable diagram, with typed slots and binders.", None, []),
    "recheck_diagram": ("Re-run a diagram's recorded checks in Python (never done by the browser); one boolean per step.",
                        "step = viz.rewrite_step((x + 1)**2, expand((x + 1)**2), action={'op': 'expand', 'path': []})\n"
                        "viz.recheck_diagram(viz.proof_history([step]))", []),
    # data, services, publication
    "large_heatmap": ("A finite regular grid (up to 1024 x 1024) with semantic zoom: tiles carry exact source-cell means and counts.",
                      "fig = viz.large_heatmap([[1, 2], [3, 4]])\n" + _F2, []),
    "unpack_data": ("The original rows of a packed figure, never the display aggregation.",
                    "viz.unpack_data(viz.large_list_plot([(0, 0), (1, 1)]))", []),
    "recheck_enclosures": ("Re-evaluate the retained boxes of an `enclosure_plot` at a precision; returns statuses and containment.", None, []),
    "verify_publication": ("Check a published bundle directory offline, without executing its HTML or loading a kernel.",
                           "import tempfile\nd = tempfile.mkdtemp()\nviz.plot(sin(x), x=(0, 1)).publish(d)\n"
                           "r = viz.verify_publication(d)\nr['format'], sorted(r['files']), r['trust']", []),
    "with_numeric_backend": ("Request the optional bounded WASM arithmetic backend; unsupported programs keep the JavaScript interpreter.",
                             "viz.with_numeric_backend(viz.plot(sin(x), x=(0, 1)), 'javascript').spec.to_dict()['schema']", []),
    "wolfbook_adapter": ("The path of the installed Wolfram/Wolfbook adapter file (`WolfViz.wl`); load it with `Get[path]`.",
                         "viz.wolfbook_adapter().name", []),
    "function_support": ("The native function catalogue with the browser float64 coverage by head name.",
                         "'sin' in viz.function_support()", []),
}


def _usage(viz, name):
    obj = getattr(viz, name)
    if inspect.isclass(obj):
        sig = str(inspect.signature(obj))
        sig = sig.replace(" -> None", "")
    else:
        sig = str(inspect.signature(obj))
    if len(sig) > 150:
        sig = sig[:147].rsplit(",", 1)[0] + ", ...)"
    return f"viz.{name}{sig}"


def _generated(handwritten):
    import wolfsymb.viz as viz
    out = []
    done = {e.name[4:] for e in handwritten} | SPECIAL_VIZ
    for name in viz.__all__:
        if name in done:
            continue
        summary, code, aliases = _GEN[name]
        ex = {"Basic examples": [code]} if code else {}
        out.append(entry(f"viz.{name}", [(_usage(viz, name), summary)], summary=summary, module="wolfsymb.viz",
                         impl=f"wolfsymb.viz.{name}", aliases=aliases, examples=ex, setup=SETUP + "z = symbols('z')[0]\n",
                         guides=GV, related=[]))
    return out


# ---------------------------------------------------------------------------------------------- guide sections

_SECTIONS = [
    ("Scripts: 2D and 3D plots", ["plot", "plot3d", "densityPlot", "contourPlot", "parametricPlot", "listPlot"]),
    ("Scripts: core numeric services", ["samplePlot", "enclosurePlot"]),
    ("Scripts: controls, composition and export", ["slider", "gridPlot", "overlayPlot", "savePlot", "publishPlot"]),
    ("Scripts: algebra diagrams", ["expressionGraph", "tensorNetwork"]),
    ("Python: functions of one variable", ["explore", "sample_plot", "enclosure_plot", "viz.parametric", "viz.polar", "viz.fill_between",
                                           "viz.stacked_curves", "viz.recheck_enclosures"]),
    ("Python: fields, contours, regions", ["viz.density", "viz.contour", "viz.contourf", "viz.implicit", "viz.region", "viz.lt", "viz.le",
                                           "viz.gt", "viz.ge", "viz.eq", "viz.Condition"]),
    ("Python: vector fields and flows", ["viz.vector", "viz.stream", "viz.stream_density", "viz.lic", "viz.phase_portrait", "viz.vector_data"]),
    ("Python: supplied data series", ["viz.list_plot", "viz.list_line", "viz.step", "viz.stem", "viz.area", "viz.bubble", "viz.band",
                                      "viz.errorbar", "viz.list_polar", "viz.stacked_area"]),
    ("Python: grids, matrices and meshes", ["viz.heatmap", "viz.matrix_plot", "viz.sparsity", "viz.categorical_heatmap", "viz.list_contour",
                                            "viz.list_contourf", "viz.triangulation", "viz.tripcolor", "viz.tricontour", "viz.tricontourf"]),
    ("Python: statistics", ["viz.histogram", "viz.ecdf", "viz.survival", "viz.kde", "viz.rug", "viz.box", "viz.violin", "viz.quantile",
                            "viz.qq", "viz.pp", "viz.residual", "viz.covariance_ellipse", "viz.histogram2d", "viz.density_histogram",
                            "viz.hexbin", "viz.kde2d", "viz.joint_plot", "viz.correlation", "viz.bar", "viz.pie", "viz.mosaic"]),
    ("Python: time, coordinates, relations, maps", ["viz.time_series", "viz.timeline", "viz.ohlc", "viz.calendar_heatmap", "viz.ternary",
                                                   "viz.radar", "viz.parallel", "viz.smith", "viz.graph", "viz.tree", "viz.dendrogram",
                                                   "viz.sankey", "viz.chord", "viz.project", "viz.spatial", "viz.choropleth"]),
    ("Python: complex analysis", ["viz.complex_plot", "viz.complex_density", "viz.complex_contour", "viz.complex_grid",
                                  "viz.complex_heatmap", "viz.complex_list", "viz.complex_parametric", "viz.re_im", "viz.abs_arg",
                                  "viz.complex_lab", "viz.gpl_continuation", "viz.hpl_continuation", "viz.ContinuationAdapter"]),
    ("Python: 3D surfaces, curves and fields", ["viz.surface", "viz.parametric3d", "viz.parametric_surface", "viz.implicit_plot3d",
                                                "viz.slice_plot", "viz.volume_plot", "viz.vector_plot3d", "viz.stream_plot3d",
                                                "viz.mesh", "viz.list_plot3d", "viz.list_volume_plot", "viz.list_isosurface",
                                                "viz.list_slice_plot"]),
    ("Python: scenes, primitives and transforms", ["viz.graphics", "viz.Primitive", "viz.Style", "viz.style", "viz.Transform",
                                                   "viz.translate", "viz.rotate", "viz.scale", "viz.point", "viz.line", "viz.arrow",
                                                   "viz.polygon", "viz.rectangle", "viz.circle", "viz.ellipse", "viz.disk", "viz.path",
                                                   "viz.bezier", "viz.text", "viz.annotation", "viz.image", "viz.group"]),
    ("Python: 3D scenes", ["viz.graphics3d", "viz.Primitive3D", "viz.Transform3D", "viz.translate3d", "viz.rotate3d", "viz.scale3d",
                           "viz.camera3d", "viz.light3d", "viz.clip_plane", "viz.point3d", "viz.line3d", "viz.arrow3d", "viz.sphere",
                           "viz.cuboid", "viz.cylinder", "viz.cone", "viz.polygon3d", "viz.text3d", "viz.group3d"]),
    ("Python: composition and interaction", ["viz.grid", "viz.overlay", "viz.inset", "viz.colorbar", "viz.ColorBar", "slider", "viz.Slider",
                                             "viz.selector", "viz.Selector", "viz.locator", "viz.probe", "viz.animate"]),
    ("Python: algebra and proof diagrams", ["viz.expression_graph", "viz.tensor_network", "viz.rewrite_step", "viz.rewrite_diff",
                                            "viz.proof_history", "viz.strategy_trace", "viz.diagram_source", "viz.recheck_diagram",
                                            "viz.DiagramStep"]),
    ("Python: figures, large data and publication", ["viz.Figure", "viz.VisualSpec", "viz.large_list_plot", "viz.large_heatmap",
                                                     "viz.unpack_data", "viz.verify_publication", "viz.with_numeric_backend",
                                                     "viz.wolfbook_adapter", "viz.function_support"]),
]
GUIDE_SECTIONS[:] = _SECTIONS

ENTRIES = SCRIPT + PYTHON + HAND + _generated(HAND)


# ---------------------------------------------------------------------------------------------- option examples
# One explicit call for every documented option (tests/unit/test_reference_examples_coverage.py): each block passes
# the options and reads the field of the figure specification where they land.

_OD = "d = fig.spec.to_dict()\n"
_OP = "pts = [(0, 0), (1, 2), (2, 1), (3, 4)]\n"
_OM = "M = [[1, 2, 3], [4, 5, 6], [7, 8, 10]]\n"
_OT = "pts = [(0, 0, 1), (1, 0, 2), (0, 1, 3), (1, 1, 4)]\ntri = [(0, 1, 3), (0, 3, 2)]\n"
_OF = "x, y, a = symbols('x y a')\n"
_OS = "p = fig.spec.to_dict()['plots'][0]\n"
_GJ = ("gj = {'type': 'FeatureCollection', 'features': [{'type': 'Feature', 'id': 'A', 'properties': {'v': 3}, "
       "'geometry': {'type': 'Polygon', 'coordinates': [[[0, 0], [1, 0], [1, 1], [0, 0]]]}}]}\n")
_OTN = ("from wolfsymb.tensor import index_space, tensor_head, antisymmetric\nL = index_space('L', dim=4)\n"
        "a, b = L.indices('a b')\nA = tensor_head('A', [L, L], antisymmetric(2))\nV = tensor_head('V', [L])\n"
        "W = tensor_head('W', [L])\nexpr = A(a, b) * V(-a) * W(-b)\n")

OPTION_EXAMPLES = {
    # --- Python entry points
    "plot": [
        "fig = viz.plot(sin(x), x=(0, 6), xlabel='t', ylabel='y', labels=['sine'], theme='dark', width=600, height=300)\n" + _OD
        + "(d['xlabel'], d['ylabel'], d['theme'], (d['width'], d['height']), d['layers'][0]['label'])",
        "fig = viz.plot(sin(x), variable=x, domain=(1, 5), yrange=(-2, 2), quality='preview', exclusions=(3,))\n" + _OD
        + "(d['domain'], d['yrange'], d['quality'], d['layers'][0]['exclusions'])",
        "ticks = {'x': [[1, 'one'], [10, 'ten']]}\n"
        "fig = viz.plot(a*x, x=(1, 10), parameters={a: viz.slider(0, 3, value=1)}, xscale='log', yscale='log', ticks=ticks, units={'x': 's'})\n"
        + _OD + "(d['scales'], d['ticks'], d['units'], [i['name'] for i in d['inputs']])",
    ],
    "sample_plot": [
        "fig = sample_plot(sin(x), (x, 0, 6), samples=5, backend='compiled', component='im')\n" + _OD
        + "s = d['data_context']['numeric_service']\n(s['backend'], s['component'])",
        "fig = sample_plot(sin(x), (x, 0, 6), samples=9, time_limit=60, cancel=lambda: False)\nlen(fig.spec.to_dict()['plots'][0]['data'])",
    ],
    "enclosure_plot": [
        "fig = enclosure_plot(sin(x), (x, 0, 6), cells=8, time_limit=60, cancel=lambda: False)\nlen(fig.spec.to_dict()['scene'])",
    ],
    # --- scenes and primitives
    "viz.Style": [
        "s = viz.Style(stroke='#ff0000', fill='#00ff00', opacity=0.5, dash=(4, 2), linecap='round', linejoin='bevel')\ns.to_dict()",
        "viz.Style(size=6, font_size=14).to_dict()",
    ],
    "viz.Transform": ["viz.Transform(matrix=(1, 0, 0, 1, 5, -2))"],
    "viz.graphics": [
        "fig = viz.graphics([viz.circle((0, 0))], title='T', xlabel='a', ylabel='b', width=400, height=300, theme='dark')\n" + _OD
        + "(d['title'], d['xlabel'], d['ylabel'], (d['width'], d['height']), d['theme'])",
        "fig = viz.graphics([viz.circle((0, 0))], axes=False, aspect='auto', clip_to_view=False)\n" + _OD
        + "(d['axes'], d['aspect'], d['clip_to_view'])",
    ],
    "viz.circle": ["viz.graphics([viz.circle((0, 0), radius=3)]).spec.to_dict()['scene'][0]['radii']"],
    "viz.disk": ["viz.graphics([viz.disk((0, 0), radius=3)]).spec.to_dict()['scene'][0]['radii']"],
    "viz.arrow": ["viz.graphics([viz.arrow((0, 0), (1, 1), head_size=20)]).spec.to_dict()['scene'][0]['head_size']"],
    "viz.text": [
        "p = viz.text('x', (0, 0), math=False, anchor='start', placement='fixed', offset=(5, 5))\n"
        "n = viz.graphics([p]).spec.to_dict()['scene'][0]\n(n['math'], n['anchor'], n['placement'], n['offset'])",
    ],
    "viz.annotation": [
        "p = viz.annotation('peak', (1, 1), math=False, anchor='start', placement='fixed', offset=(5, 5), head_size=14, target_gap=2)\n"
        "n = viz.graphics([p]).spec.to_dict()['scene'][0]\n(n['anchor'], n['placement'], n['offset'], n['leader'])",
    ],
    # --- 3D
    "viz.camera3d": ["viz.camera3d(position=(1, 2, 3), target=(0, 0, 1), up=(0, 1, 0), zoom=2, fov=30)"],
    "viz.clip_plane": ["viz.clip_plane(normal=(0, 0, 1), offset=0.5, enabled=False, clip=False, section=False, color='#0000ff')"],
    "viz.light3d": ["viz.light3d(kind='point', color='#ff0000', intensity=2)"],
    "viz.cone": ["viz.graphics3d([viz.cone(start=(0, 0, 0), end=(0, 0, 2), radius=0.5)]).spec.to_dict()['three']['nodes'][0]['points']"],
    "viz.cylinder": ["viz.graphics3d([viz.cylinder(start=(0, 0, 0), end=(0, 0, 2), radius=0.5)]).spec.to_dict()['three']['nodes'][0]['radius']"],
    "viz.cuboid": ["n = viz.graphics3d([viz.cuboid(lower=(0, 0, 0), upper=(2, 3, 4))]).spec.to_dict()['three']['nodes'][0]\n(n['lower'], n['upper'])"],
    "viz.sphere": ["n = viz.graphics3d([viz.sphere(center=(1, 2, 3), radius=2)]).spec.to_dict()['three']['nodes'][0]\n(n['center'], n['radius'])"],
    "viz.rotate3d": ["viz.rotate3d(1.0, axis=(1, 0, 0))"],
    "viz.scale3d": ["viz.scale3d(2, y=3, z=4)"],
    "viz.text3d": [
        "n = viz.graphics3d([viz.text3d('x', (0, 0, 0), math=False, occlude=False, font_size=20)]).spec.to_dict()['three']['nodes'][0]\n"
        "(n['math'], n['occlude'], n['font_size'])",
    ],
    "viz.parametric3d": [
        "fig = viz.parametric3d([a*cos(t), sin(t), t], variable=t, t=(0, 6), resolution=32, label='helix', parameters={a: viz.slider(0, 2, value=1)})\n"
        "n = fig.spec.to_dict()['three']['nodes'][0]\n(n['label'], n['resolution'], [i['name'] for i in fig.spec.to_dict()['inputs']])",
    ],
    "viz.parametric_surface": [
        "fig = viz.parametric_surface([u, v, a*u*v], variable_u=u, variable_v=v, u=(0, 1), v=(0, 1), resolution=8, label='S', parameters={a: viz.slider(0, 3, value=1)})\n"
        "n = fig.spec.to_dict()['three']['nodes'][0]\n(n['label'], [i['name'] for i in fig.spec.to_dict()['inputs']])",
    ],
    "viz.surface": ["fig = viz.surface(x*y, variable_x=x, variable_y=y, x=(0, 1), y=(0, 1), label='saddle')\nfig.spec.to_dict()['three']['nodes'][0]['label']"],
    "viz.list_plot3d": ["fig = viz.list_plot3d([(0, 0, 0), (1, 0, 1), (0, 1, 1)], ids=['a', 'b', 'c'])\nfig.spec.to_dict()['three']['nodes'][0]['ids']"],
    "viz.mesh": ["fig = viz.mesh([(0, 0, 0), (1, 0, 0), (0, 1, 0)], [(0, 1, 2)], ids=['tri'])\nfig.spec.to_dict()['three']['nodes'][0]['ids']"],
    # --- curves, fields, contours
    "viz.fill_between": [
        "fig = viz.fill_between(a*x, lower=0, variable=x, x=(0, 1), parameters={a: viz.slider(0, 2, value=1)}, color='#ff0000', fill='#00ff00', yrange=(-1, 3))\n" + _OD
        + "(d['plots'][0]['color'], d['plots'][0]['fill'], d['yrange'], [i['name'] for i in d['inputs']])",
    ],
    "viz.stacked_curves": [
        "fig = viz.stacked_curves([a*x, x*x], variable=x, x=(0, 1), parameters={a: viz.slider(0, 2, value=1)})\n[i['name'] for i in fig.spec.to_dict()['inputs']]",
    ],
    "viz.abs_arg": [
        "fig = viz.abs_arg(exp(I*a*x), variable=x, x=(0, 6), parameters={a: viz.slider(0, 3, value=1)})\n[b['name'] for b in fig.spec.to_dict()['bindings']]",
    ],
    "viz.re_im": [
        "fig = viz.re_im(exp(I*a*x), variable=x, x=(0, 6), parameters={a: viz.slider(0, 3, value=1)})\n[i['name'] for i in fig.spec.to_dict()['inputs']]",
    ],
    "viz.density": [
        "fig = viz.density(x*y, x=(0.1, 1), y=(0.1, 1), norm='log', levels=4, labels=True, resolution=16, show_colorbar=False)\n" + _OS
        + "(p['color_scale']['norm'], p['levels'], p['contour_labels'], p['resolution'], p['show_colorbar'])",
        "fig = viz.density(a*x*y, x=(0, 1), y=(0, 1), parameters={a: viz.slider(0, 3, value=1)})\n[i['name'] for i in fig.spec.to_dict()['inputs']]",
    ],
    "viz.contour": [
        "fig = viz.contour(x*y, x=(0.1, 1), y=(0.1, 1), colors='heat', color_range=(0.01, 1), norm='log', labels=True)\n" + _OS
        + "(p['color_scale']['domain'], p['color_scale']['norm'], p['color_scale']['colors'][0], p['contour_labels'])",
        "fig = viz.contour(x*y, x=(0, 1), y=(0, 1), resolution=16, show_colorbar=False, mask=viz.gt(x, y))\n" + _OS
        + "(p['resolution'], p['show_colorbar'], 'mask' in p)",
        "fig = viz.contour(a*x*y, x=(0, 1), y=(0, 1), parameters={a: viz.slider(0, 3, value=1)})\n[i['name'] for i in fig.spec.to_dict()['inputs']]",
    ],
    "viz.contourf": [
        "fig = viz.contourf(x*y, x=(0.1, 1), y=(0.1, 1), colors='heat', color_range=(0.01, 1), norm='log', labels=True)\n" + _OS
        + "(p['color_scale']['domain'], p['color_scale']['norm'], p['color_scale']['colors'][0], p['contour_labels'])",
        "fig = viz.contourf(x*y, x=(0, 1), y=(0, 1), resolution=16, show_colorbar=False, mask=viz.gt(x, y))\n" + _OS
        + "(p['resolution'], p['show_colorbar'], 'mask' in p)",
        "fig = viz.contourf(a*x*y, x=(0, 1), y=(0, 1), parameters={a: viz.slider(0, 3, value=1)})\n[i['name'] for i in fig.spec.to_dict()['inputs']]",
    ],
    # --- grids, matrices and meshes
    "viz.heatmap": [
        _OM + "fig = viz.heatmap(M, colors='heat', color_range=(1, 20), norm='log')\n" + _OS
        + "(p['color_scale']['colors'][0], p['color_scale']['domain'], p['color_scale']['norm'])",
        _OM + "fig = viz.heatmap(M, mode='contourf', levels=4, interpolation='linear')\n" + _OS
        + "(p['mode'], p['levels'], p['interpolation'])",
        _OM + "fig = viz.heatmap(M, label='V', show_colorbar=False, resolution=16)\n" + _OS
        + "(p['label'], p['show_colorbar'], p['resolution'])",
        "fig = viz.heatmap([[1, 2], [3, 4]], mode='contour', labels=True, mask=[[False, True], [False, False]])\n"
        "p = fig.spec.to_dict()['plots'][0]\n(p['contour_labels'], p['grid'])",
    ],
    "viz.large_heatmap": [
        "fig = viz.large_heatmap([[1, 2], [3, 4]], x=(0, 3), y=(0, 3), colors='heat', color_range=(0, 20))\n" + _OD
        + "(d['domain'], d['yrange'], d['plots'][0]['color_scale']['domain'])",
    ],
    "viz.complex_heatmap": [
        "fig = viz.complex_heatmap([[1 + 1j, 2], [3, 4j]], x=[0, 1, 2], y=[0, 1, 2], component='arg', domain_coloring=False)\n" + _OS
        + "(p['component'], p['grid_domain'])",
    ],
    "viz.categorical_heatmap": [
        "fig = viz.categorical_heatmap([['a', 'b'], ['b', 'a']], categories=['a', 'b'], colors=['#ff0000', '#0000ff'])\n" + _OS
        + "p['color_scale']['colors']",
    ],
    "viz.calendar_heatmap": [
        "fig = viz.calendar_heatmap({'2024-01-01': 1, '2024-01-05': 3}, year=2024, colors='heat')\n" + _OS + "p['color_scale']['colors'][0]",
    ],
    "viz.triangulation": [
        _OT + "fig = viz.triangulation(pts, triangles=tri, mode='tricontourf', levels=3, colors='heat', color_range=(0, 9), show_colorbar=False)\n" + _OS
        + "(p['mode'], p['triangles'], p['levels'], p['color_scale']['domain'], p['show_colorbar'])",
    ],
    "viz.tripcolor": [_OT + "fig = viz.tripcolor(pts, triangles=tri)\nfig.spec.to_dict()['plots'][0]['triangles']"],
    "viz.tricontour": [_OT + "fig = viz.tricontour(pts, triangles=tri)\nfig.spec.to_dict()['plots'][0]['triangles']"],
    "viz.tricontourf": [_OT + "fig = viz.tricontourf(pts, triangles=tri)\nfig.spec.to_dict()['plots'][0]['triangles']"],
    "viz.vector_data": [
        "fig = viz.vector_data([0, 1], [0, 1], [[1, 1], [1, 1]], [[0, 0], [1, 1]], mode='stream')\nfig.spec.to_dict()['plots'][0]['mode']",
    ],
    # --- supplied data series
    "viz.list_plot": [
        _OP + "fig = viz.list_plot(pts, mode='area', baseline=1, fill='#00ff00', color='#ff0000', label='L', marker_size=6)\n" + _OS
        + "(p['mode'], p['baseline'], p['fill'], p['color'], p['label'], p['marker_size'])",
        _OP + "fig = viz.list_plot(pts, errors={'y': [(.1, .1), (.2, .2), (.1, .1), (.3, .3)]}, xrange=(-1, 5), yrange=(-1, 6))\n" + _OD
        + "(d['domain'], d['yrange'], list(d['plots'][0]['errors']))",
        _OP + "fig = viz.list_plot(pts, ids=['a', 'b', 'c', 'd'], metadata={'source': 'demo'})\nfig.spec.to_dict()['plots'][0]['ids']",
    ],
    "viz.large_list_plot": [
        _OP + "fig = viz.large_list_plot(pts, color='#ff0000', label='L', xrange=(-1, 5), yrange=(-1, 6))\n" + _OD
        + "(d['domain'], d['yrange'], d['plots'][0]['color'])",
    ],
    "viz.unpack_data": [
        "lp = viz.large_list_plot([(0, 0), (1, 1)])\nlq = viz.large_list_plot([(0, 5), (1, 7)])\nviz.unpack_data(viz.overlay(lp, lq), plot=1)",
    ],
    "viz.list_polar": ["fig = viz.list_polar([(1, 0), (2, 90)], degrees=True)\nfig.spec.to_dict()['data_context']['angular_unit']"],
    "viz.complex_list": ["fig = viz.complex_list([1 + 1j, 2], joined=True)\nfig.spec.to_dict()['plots'][0]['mode']"],
    "viz.errorbar": ["fig = viz.errorbar([(0, 1), (1, 2)], yerr=[.1, .2], xerr=[.1, .1])\nlist(fig.spec.to_dict()['plots'][0]['errors'])"],
    "viz.stacked_area": ["fig = viz.stacked_area([[1, 2], [2, 3]], x=[0, 1], normalize=True)\nfig.spec.to_dict()['plots'][-1]['data']"],
    # --- statistics
    "viz.bar": ["fig = viz.bar([1, 2], horizontal=True)\nfig.spec.to_dict()['data_context']['horizontal']"],
    "viz.box": ["fig = viz.box([[1, 2, 3, 4], [2, 3, 4, 9]], labels=['p', 'q'], color='#ff0000')\n[s['group'] for s in fig.spec.to_dict()['data_context']['summaries']]"],
    "viz.violin": ["fig = viz.violin([[1, 2, 3, 4], [2, 3, 4, 9]], bandwidth=0.5, labels=['p', 'q'])\nfig.spec.to_dict()['data_context']['groups'][0]['bandwidth']"],
    "viz.chord": ["fig = viz.chord([[0, 1], [1, 0]], labels=['p', 'q'])\nfig.spec.to_dict()['data_context']['labels']"],
    "viz.correlation": ["fig = viz.correlation([[1, 2, 3], [2, 1, 3]], labels=['p', 'q'])\nfig.spec.to_dict()['data_context']['labels']"],
    "viz.covariance_ellipse": [_OP + "fig = viz.covariance_ellipse(pts, sigma=2)\nfig.spec.to_dict()['data_context']['sigma']"],
    "viz.ecdf": ["fig = viz.ecdf([1, 2, 3], weights=[1, 2, 3], survival=True)\nd = fig.spec.to_dict()['data_context']\n(d['kind'], d['total_weight'])"],
    "viz.hexbin": [_OP + "fig = viz.hexbin(pts, gridsize=5, weights=[1, 2, 3, 4])\nd = fig.spec.to_dict()['data_context']\n(d['total_weight'], round(d['hex_radius'], 3))"],
    "viz.histogram": ["fig = viz.histogram([1, 2, 2, 3], bins=4, range=(0, 4), weights=[1, 2, 3, 4], color='#ff0000')\nd = fig.spec.to_dict()['data_context']\n(d['edges'], d['counts'])"],
    "viz.histogram2d": [_OP + "fig = viz.histogram2d(pts, bins=2, normalization='probability', weights=[1, 2, 3, 4], xrange=(-1, 4), yrange=(-1, 5))\nfig.spec.to_dict()['data_context'].get('normalization')"],
    "viz.kde": ["fig = viz.kde([1, 2, 2, 3], weights=[1, 2, 3, 4], bandwidth=0.2)\nd = fig.spec.to_dict()['data_context']\n(d['bandwidth'], d['total_weight'])"],
    "viz.kde2d": [_OP + "fig = viz.kde2d(pts, bandwidth=0.3, resolution=16, contours=True)\nfig.spec.to_dict()['data_context']['bandwidth']"],
    "viz.mosaic": ["fig = viz.mosaic([[1, 2], [3, 4]], row_labels=['r', 's'], column_labels=['c', 'd'])\nd = fig.spec.to_dict()['data_context']\n(d['row_labels'], d['column_labels'])"],
    "viz.pie": ["fig = viz.pie([1, 2], donut=0.5)\nfig.spec.to_dict()['data_context']['kind']"],
    "viz.pp": ["fig = viz.pp([1, 2, 3, 4], reference=[1, 2, 3, 5], model='normal')\nfig.spec.to_dict()['data_context']['reference_count']"],
    "viz.qq": ["fig = viz.qq([1, 2, 3, 4], reference=[1, 2, 3, 5], model='normal')\nfig.spec.to_dict()['data_context']['reference_count']"],
    "viz.rug": ["fig = viz.rug([1, 2], height=0.2)\nfig.spec.to_dict()['yrange']"],
    # --- time, coordinates, relations, maps
    "viz.dendrogram": ["fig = viz.dendrogram([[0, 1, 1.0, 2]], labels=['p', 'q'])\nfig.spec.to_dict()['data_context']['labels']"],
    "viz.sankey": ["fig = viz.sankey([('a', 'b', 1)], labels={'a': 'A'})\nlen(fig.spec.to_dict()['scene'])"],
    "viz.tree": ["fig = viz.tree([('a', 'b'), ('a', 'c')], labels={'a': 'A'})\nfig.spec.to_dict()['data_context']['nodes']"],
    "viz.graph": [
        "fig = viz.graph(['a', 'b'], [('a', 'b')], directed=True, layout='line', positions={'a': (0, 0), 'b': (1, 1)})\n"
        "d = fig.spec.to_dict()['data_context']\n(d['directed'], d['layout'], d['positions'])",
    ],
    "viz.radar": ["fig = viz.radar([[1, 2, 3], [2, 3, 1]], labels=['p', 'q', 'r'], ranges=[(0, 5)] * 3)\nd = fig.spec.to_dict()['data_context']\n(d['labels'], d['ranges'])"],
    "viz.parallel": ["fig = viz.parallel([[1, 2, 3], [2, 3, 1]], labels=['p', 'q', 'r'], ranges=[(0, 5)] * 3)\nd = fig.spec.to_dict()['data_context']\n(d['labels'], d['ranges'])"],
    "viz.ternary": ["fig = viz.ternary([(.2, .3, .5), (.4, .4, .2)], labels=('p', 'q', 'r'), joined=True)\nfig.spec.to_dict()['plots'][0]['mode']"],
    "viz.smith": ["fig = viz.smith([.1 + .2j, .3j], reference=50, joined=False)\nd = fig.spec.to_dict()\n(d['data_context']['reference'], d['plots'][0]['mode'])"],
    "viz.ohlc": ["fig = viz.ohlc([('2024-01-01', 1, 2, 0, 1.5)], timezone='Europe/Paris', candlestick=False)\nd = fig.spec.to_dict()['data_context']\n(d['kind'], d['timezone'])"],
    "viz.time_series": ["fig = viz.time_series([('2024-01-01', 1)], timezone='Europe/Paris')\nfig.spec.to_dict()['scales']['x']['timezone']"],
    "viz.timeline": ["fig = viz.timeline([('a', '2024-01-01', '2024-01-02')], timezone='Europe/Paris')\nfig.spec.to_dict()['scales']['x']['timezone']"],
    "viz.project": ["m = viz.project((10, 20), projection='mercator')\n(m, viz.project(m, projection='mercator', inverse=True))"],
    "viz.spatial": [
        _GJ + "fig = viz.spatial(gj, projection='mercator', values={'A': 3}, colors='heat')\nd = fig.spec.to_dict()['data_context']\n(d['projection'], d['values'], d['color_scale']['colors'][0])",
        _GJ + "fig = viz.spatial(gj, value_key='v')\nfig.spec.to_dict()['data_context']['values']",
    ],
    "viz.choropleth": [
        _GJ + "fig = viz.choropleth(gj, values={'A': 1})\nfig.spec.to_dict()['data_context']['values']",
        _GJ + "fig = viz.choropleth(gj, value_key='v')\nfig.spec.to_dict()['data_context']['values']",
    ],
    # --- complex analysis
    "viz.complex_lab": [
        "w = symbols('w')[0]\nfig = viz.complex_lab(log(w), variable=w, path=[(1, 0), (0, 1), (-1, 0)], closed=False, sheet=1)\n"
        "c = fig.spec.to_dict()['complex_analysis']['initial']\n(c['path'], c['closed'], c['sheets'])",
        "fig = viz.complex_lab(log(z), cut_angle=1.0, cursor=0.5, scan=False, scan_resolution=8, resolution=40)\n"
        "ca = fig.spec.to_dict()['complex_analysis']\n(ca['initial']['cut_angle'], ca['initial']['cursor'], ca['resolution'], ca['scan_resolution'])",
        "fig = viz.complex_lab(log(z), xrange=(-3, 3), yrange=(-2, 2), width=900, height=700, title='log', theme='dark')\n" + _OD
        + "(d['domain'], d['yrange'], (d['width'], d['height']), d['title'], d['theme'])",
        "fig = viz.complex_lab(log(z) + a, parameters={a: viz.slider(0, 3, value=1)}, riemann=True, height_component='re', sheet_count=2)\n"
        "r = fig.spec.to_dict()['complex_analysis']['initial']['riemann']\n(r['enabled'], r['component'], r['sheets'])",
    ],
    "viz.gpl_continuation": [
        "c = viz.gpl_continuation([0, 1], base=0.5 + 0.1j, digits=20).to_dict()\n(c['base'], c['seed']['digits'], c['label'])",
    ],
    "viz.hpl_continuation": [
        "c = viz.hpl_continuation([0, 1], base=0.5 + 0.1j, digits=20).to_dict()\n(c['base'], c['seed']['digits'], c['label'])",
    ],
    "viz.recheck_enclosures": [
        "fig = enclosure_plot(sin(x), (x, 0, 6), cells=8)\nviz.recheck_enclosures(fig, prec=64)[0]",
    ],
    "viz.with_numeric_backend": [
        "fig = viz.with_numeric_backend(viz.density(x*y, x=(0, 1), y=(0, 1)), backend='javascript')\nfig.spec.to_dict()['plots'][0]['program']['backend']",
    ],
    # --- composition and interaction
    "viz.grid": [
        "f1 = viz.plot(sin(x), x=(0, 6))\nf2 = viz.plot(cos(x), x=(0, 6))\n"
        "fig = viz.grid([f1, f2], columns=2, sharey=True, names=['A', 'B'], width=800, height=300, gap=8)\n" + _OD
        + "([(p['name'], p['rect']) for p in d['panels']], d['links'])",
        "f1 = viz.plot(sin(x), x=(0, 6))\nf2 = viz.plot(cos(x), x=(0, 6))\n"
        "fig = viz.grid([f1, f2], legend='none', title='pair', theme='dark')\n" + _OD + "(d['legend'], d['title'], d['theme'])",
        "a = symbols('a')[0]\nf1 = viz.plot(a*sin(x), x=(0, 6), parameters={a: viz.slider(0, 3, value=1)})\nf2 = viz.plot(a*cos(x), x=(0, 6), parameters={a: viz.slider(0, 3, value=1)})\n"
        "[len(viz.grid([f1, f2], shared_parameters=s).spec.to_dict()['bindings']) for s in (True, False)]",
        "h1 = viz.heatmap([[1, 2], [3, 4]], show_colorbar=False)\nh2 = viz.heatmap([[2, 3], [4, 9]], show_colorbar=False)\n"
        "bar = viz.colorbar(0, 10, label='v', panels=['panel:0', 'panel:1'])\nfig = viz.grid([h1, h2], colorbars=[bar])\nfig.spec.to_dict()['colorbars']",
    ],
    "viz.inset": [
        "base = viz.plot(sin(x), x=(0, 6))\ndetail = viz.plot(sin(x), x=(0, 1))\n"
        "fig = viz.inset(base, detail, bounds=(0.1, 0.1, 0.4, 0.4), legend='none', title='zoom')\n" + _OD
        + "[(p['id'], p['rect']) for p in d['panels']]",
        "a = symbols('a')[0]\nbase = viz.plot(a*sin(x), x=(0, 6), parameters={a: viz.slider(0, 3, value=1)})\ndetail = viz.plot(a*sin(x), x=(0, 1), parameters={a: viz.slider(0, 3, value=1)})\n"
        "[len(viz.inset(base, detail, shared_parameters=s).spec.to_dict()['bindings']) for s in (True, False)]",
        "h = viz.heatmap([[1, 2], [3, 4]], show_colorbar=False)\nbar = viz.colorbar(0, 4, panels=['main'])\n"
        "fig = viz.inset(h, h, colorbars=[bar])\nfig.spec.to_dict()['colorbars']",
    ],
    "viz.overlay": [
        "a = symbols('a')[0]\nf1 = viz.plot(a*sin(x), x=(0, 6), parameters={a: viz.slider(0, 3, value=1)})\nf2 = viz.plot(a*cos(x), x=(0, 6), parameters={a: viz.slider(0, 3, value=1)})\n"
        "[len(viz.overlay(f1, f2, shared_parameters=s).spec.to_dict()['inputs']) for s in (True, False)]",
        "f1 = viz.plot(sin(x), x=(0, 6))\nf2 = viz.plot(cos(x), x=(0, 6))\nfig = viz.overlay(f1, f2, variable='identity', title='both')\nfig.spec.to_dict()['title']",
    ],
    "viz.colorbar": [
        "viz.colorbar(0, 10, label='v', colors=('#ff0000', '#0000ff'), panels=['panel:0', 'panel:1'])",
    ],
    "viz.animate": ["viz.animate(a, seconds=2, loop=False)"],
    "viz.selector": ["viz.selector([1, 2, 4], labels=['one', 'two', 'four'], value=2)"],
    "viz.probe": ["viz.probe(1, 0, name='P')"],
    # --- algebra and proof diagrams
    "viz.expression_graph": [
        "fig = viz.expression_graph(sin(x) + x, max_nodes=8)\nlen(fig.spec.to_dict()['algebra']['graphs'][0]['nodes'])",
    ],
    "viz.tensor_network": [
        _OTN + "fig = viz.tensor_network(expr, canonical=True, symmetry=(0, 0))\nc = fig.spec.to_dict()['algebra']\n(len(c['frames']), c['frames'][1]['label'])",
    ],
    "viz.diagram_source": [
        _OTN + "fig = viz.tensor_network(expr, symmetry=(0, 0))\n"
        "viz.diagram_source(fig, graph=1, spaces={'s:0': L}, heads={'h:0': A, 'h:1': V, 'h:2': W}) == expr",
    ],
    "viz.rewrite_step": [
        "start = (x + 1)*(x + 2)\n"
        "step = viz.rewrite_step(start, expand(start), rule='expand', action={'op': 'expand', 'path': []}, elapsed_ms=1.5, conditions=[x], cost_before=5, cost_after=4)\n"
        "s = viz.proof_history([step]).spec.to_dict()['algebra']['steps'][0]\n(s['rule'], s['check']['status'], s['elapsed_ms'], s['cost_before'], s['cost_after'])",
        "from wolfsymb.tensor import index_space, riemann_tensor, tensor_reduce\nL = index_space('L', dim=4)\na, b, c, d = L.indices('a b c d')\nR = riemann_tensor(L)\n"
        "src = R(a, b, c, d) * R(-a, -c, -b, -d)\nres = tensor_reduce(src, certify=True)\n"
        "step = viz.rewrite_step(src, res['value'], certificate=res['certificate'])\nviz.proof_history([step]).spec.to_dict()['algebra']['steps'][0]['check']['status']",
    ],
    "viz.rewrite_diff": [
        "start = (x + 1)*(x + 2)\nfig = viz.rewrite_diff(start, expand(start), rule='expand', action={'op': 'expand', 'path': []})\n"
        "s = fig.spec.to_dict()['algebra']['steps'][0]\n(s['rule'], s['check']['status'])",
        "from wolfsymb.tensor import index_space, riemann_tensor, tensor_reduce\nL = index_space('L', dim=4)\na, b, c, d = L.indices('a b c d')\nR = riemann_tensor(L)\n"
        "src = R(a, b, c, d) * R(-a, -c, -b, -d)\nres = tensor_reduce(src, certify=True)\n"
        "fig = viz.rewrite_diff(src, res['value'], certificate=res['certificate'])\nfig.spec.to_dict()['algebra']['steps'][0]['check']['status']",
    ],
    "viz.strategy_trace": [
        "e = (x**2 - 1)/(x - 1)\nreport = simplify(e, report=True)\nfig = viz.strategy_trace(e, report=report)\n"
        "fig.spec.to_dict()['algebra']['steps'][0]['rule']",
    ],
}
for _e in ENTRIES:
    if _e.name in OPTION_EXAMPLES:
        _e.examples.setdefault("Options", []).extend(OPTION_EXAMPLES[_e.name])


# ---------------------------------------------------------------------------------------------- option texts
# Texts for the options that the builder takes from the signatures (tools/build_reference.py, auto_options) and for
# which neither the docstring nor the common table has a sentence. Keys are "<viz name>.<option>" (the name without
# the "viz." prefix) or a bare option name for texts that hold for every function of this file that has the option.
# Only options that exist in a signature are filled in (the build checks that documented options exist).

_PAL = "a palette name (\"viridis\", \"diverging\", \"gray\", \"heat\", \"phase\") or a list of colors"
_PARAMS = "a mapping symbol -> `viz.slider(...)`, `viz.selector(...)` or a fixed number for the parameters of the expressions"
_RANGE = "(lo, hi) of the range, or (symbol, lo, hi) when the variable is not the free symbol of that name"
_TZ = "IANA time zone (e.g. \"Europe/Berlin\") in which naive dates and times are read; times are stored as Unix seconds"
_W = "nonnegative weights of the observations, one per value (default: 1 each; the total must be positive)"
_BW_SILVERMAN = "Gaussian kernel bandwidth (default: Silverman's rule 1.06 sigma n^(-1/5) with the effective sample size)"
_JOINED = "join the points by a line in input order (False: markers only)"
_CAT = "category labels, one per position (default \"1\", \"2\", ...); a dict input supplies them from its keys"
_MATH = "typeset the text as LaTeX math (False: plain text)"
_ANCHOR = "horizontal anchor of the text at its position: \"start\", \"middle\" or \"end\""
_CANCEL = "a callable checked between bounded chunks; when it returns True the computation stops and the figure keeps the finished part (it is never saved)"
_TRI = "triangles as triples of point indices (default: a Delaunay triangulation of the points)"

VIZ_OPTION_TEXT = {
    # shared by every function of this file that has the option
    "title": "figure title (LaTeX allowed; empty: no title)",
    "width": "figure width in pixels",
    "height": "figure height in pixels",
    "theme": "\"paper\", \"explore\", \"talk\" or \"dark\"",
    "parameters": _PARAMS,
    # Python entry points
    "slider.value": "initial value (default: the minimum); with `step` it must lie on the step grid",
    "slider.step": "step of the control (positive); None (default): a continuous slider",
    "sample_plot.samples": "number of sample points, an integer from 2 to 2048",
    "sample_plot.component": "the part of the sampled value that is plotted: \"re\", \"im\" or \"abs\"",
    "sample_plot.cancel": _CANCEL,
    "enclosure_plot.cells": "number of boxes into which the range is cut, an integer from 2 to 128",
    "enclosure_plot.cancel": _CANCEL,
    # scene primitives and styles
    "Style.stroke": "stroke color: a hexadecimal (#rgb, #rrggbb, #rrggbbaa) or named color",
    "Style.fill": "fill color: a hexadecimal or named color (\"none\" for no fill)",
    "Style.width": "stroke width in pixels (0 to 100)",
    "Style.opacity": "opacity from 0 (transparent) to 1",
    "Style.dash": "dash pattern: 1 to 16 nonnegative lengths in pixels, at least one positive",
    "Style.linecap": "line ends: \"butt\", \"round\" or \"square\"",
    "Style.linejoin": "line joins: \"round\", \"miter\" or \"bevel\"",
    "Style.size": "marker size of points in pixels (positive)",
    "Style.font_size": "font size of text in pixels (positive, at most 160)",
    "Transform.matrix": "the six affine coefficients (a, b, c, d, e, f), as in SVG: x' = a x + c y + e, y' = b x + d y + f",
    "arrow.head_size": "arrow head size in pixels (1 to 100)",
    "circle.radius": "radius in the units of the coordinate frame (positive)",
    "disk.radius": "radius in the units of the coordinate frame (positive)",
    "text.math": _MATH,
    "text.offset": "displacement of the text from its position, in pixels (x, y)",
    "text.anchor": _ANCHOR,
    "text.placement": "\"auto\" lets the label layout move the text to avoid collisions, \"fixed\" keeps it; None (default) records nothing, which the renderer treats as \"auto\"",
    "annotation.position": "position of the label in the containing frame (default: the target, displaced by `offset`)",
    "annotation.offset": "displacement of the label in pixels (default (64, -48) when no position is given, else (0, 0))",
    "annotation.math": _MATH,
    "annotation.anchor": _ANCHOR,
    "annotation.placement": "\"auto\" (default) lets the layout move the label and turn the arrow (never the target); \"fixed\" keeps the label where it is",
    "annotation.head_size": "arrow head size in pixels (1 to 100)",
    "annotation.target_gap": "gap in pixels between the arrow tip and the target (0 to 100)",
    "graphics.x": "(lo, hi) of the visible x range in data coordinates",
    "graphics.y": "(lo, hi) of the visible y range in data coordinates",
    "graphics.xlabel": "x axis label (LaTeX allowed)",
    "graphics.ylabel": "y axis label (LaTeX allowed)",
    "graphics.axes": "draw the axes and ticks",
    "graphics.aspect": "\"equal\" (one data unit has the same length on both axes) or \"auto\" (fill the plot area)",
    "graphics.clip_to_view": "clip the primitives to the plot area",
    # composition and interaction
    "grid.columns": "number of columns of a flat list (default min(2, n), at most 16); omit it for a nested list of rows",
    "grid.sharex": "share the x axis between panels: False, True, \"row\" or \"column\"",
    "grid.sharey": "share the y axis between panels: False, True, \"row\" or \"column\"",
    "grid.shared_parameters": "controls with the same parameter identity and settings drive all panels together",
    "grid.legend": "\"shared\" (one legend under the document), \"panel\" (legends inside the panels) or \"none\"",
    "grid.colorbars": "additional `viz.colorbar(...)` values drawn under the document",
    "grid.names": "one display name per nonempty cell",
    "grid.width": "width of the whole document in pixels (240 to 4800)",
    "grid.height": "height of the whole document in pixels (default: from the number of rows)",
    "grid.gap": "gap between cells in pixels (0 to 100)",
    "grid.theme": "document theme: \"paper\", \"explore\", \"talk\" or \"dark\" (default: the theme of the first panel)",
    "inset.shared_parameters": "controls with the same parameter identity and settings drive both panels together",
    "inset.legend": "\"shared\" (one legend under the document), \"panel\" or \"none\"",
    "inset.colorbars": "additional `viz.colorbar(...)` values drawn under the document",
    "colorbar.label": "label of the colorbar (LaTeX allowed)",
    "colorbar.colors": "color stops from the minimum to the maximum",
    "colorbar.panels": "ids of the panels the colorbar describes (empty: the whole document)",
    "selector.labels": "display labels of the choices, one per value (default: the values)",
    "selector.value": "initially selected value (default: the first value)",
    "animate.seconds": "duration of one sweep of the parameter range, in seconds",
    "animate.loop": "restart the sweep at the end (False: stop)",
    # curves and fields of expressions
    "polar.theta": "angle range in radians: " + _RANGE,
    "fill_between.lower": "the lower boundary: an expression or a number (default 0)",
    "fill_between.color": "color of the two boundary curves",
    "fill_between.fill": "fill color of the ribbon",
    "fill_between.yrange": "(lo, hi) of the y axis (default: from 129 samples of both boundaries)",
    "implicit.level": "the curve drawn is f(x, y) = level",
    "complex_density.component": "scalar shown: \"abs\" (default), \"re\", \"im\", \"arg\" or \"logabs\"",
    "complex_contour.component": "scalar whose isolines are drawn: \"abs\" (default), \"re\", \"im\", \"arg\" or \"logabs\"",
    "phase_portrait.initial_conditions": "seed points (x, y) from which trajectories are drawn",
    # supplied data
    "list_plot.mode": "\"scatter\" (default), \"line\", \"step\", \"stem\", \"lollipop\", \"area\", \"band\" or \"bubble\"",
    "list_plot.ids": "row identities, one per point (default \"0\", \"1\", ...), used by selection, probes and linked views",
    "list_plot.color": "color of the markers and lines",
    "list_plot.label": "legend label (LaTeX allowed)",
    "list_plot.baseline": "y value from which stems, lollipops and areas are drawn",
    "list_plot.marker_size": "marker size in pixels",
    "list_plot.errors": "error bars {\"x\": ..., \"y\": ...}, each a number or one value or (minus, plus) pair per point (as `viz.errorbar`)",
    "list_plot.fill": "fill color of areas and bands",
    "list_plot.xrange": "(lo, hi) of the x axis (default: from the data)",
    "list_plot.yrange": "(lo, hi) of the y axis (default: from the data)",
    "list_plot.metadata": "a JSON object stored with the figure's data context",
    "list_polar.degrees": "angles are in degrees (default: radians)",
    "complex_list.joined": _JOINED,
    "errorbar.xerr": "x errors: a number for every point, or per point a value or a (minus, plus) pair",
    "errorbar.yerr": "y errors: a number for every point, or per point a value or a (minus, plus) pair",
    "stacked_area.x": "x coordinates, one per column (default 0, 1, ...)",
    "stacked_area.normalize": "scale every column so that the series sum to 1",
    "heatmap.x": "cell edges along x, or (lo, hi) for evenly spaced cells (default: 0 to the number of columns)",
    "heatmap.y": "cell edges along y, or (lo, hi) for evenly spaced cells (default: 0 to the number of rows)",
    "heatmap.mode": "\"density\" (default), \"contour\" or \"contourf\"",
    "heatmap.label": "colorbar label (LaTeX allowed)",
    "heatmap.interpolation": "\"nearest\" (cells; default for density) or \"linear\" (default for the contour modes)",
    "complex_heatmap.x": "cell edges along x, or (lo, hi) for evenly spaced cells",
    "complex_heatmap.y": "cell edges along y, or (lo, hi) for evenly spaced cells",
    "complex_heatmap.component": "scalar shown when domain_coloring=False: \"abs\" (default), \"re\", \"im\", \"arg\" or \"logabs\"",
    "complex_heatmap.domain_coloring": "color by the phase with a cyclic palette (True, default); False: a scalar color map of `component`",
    "categorical_heatmap.categories": "category names in display order, 1 to 32 distinct strings (default: in order of appearance)",
    "categorical_heatmap.colors": "one color per category (default: the categorical palette)",
    "vector_data.mode": "\"vector\" (arrows, default), \"stream\", \"stream-density\" or \"lic\" (line-integral convolution)",
    "triangulation.triangles": _TRI,
    "triangulation.mode": "\"tripcolor\" (default), \"tricontour\" or \"tricontourf\"",
    "triangulation.levels": "number of contour levels or an explicit list of levels",
    "triangulation.colors": _PAL,
    "triangulation.color_range": "(lo, hi) of the color scale (default: the range of the values)",
    "triangulation.show_colorbar": "draw the colorbar",
    "tripcolor.triangles": _TRI,
    "tricontour.triangles": _TRI,
    "tricontourf.triangles": _TRI,
    # statistics
    "histogram.bins": "number of equal bins (1 to 128) or a list of 2 to 129 increasing edges",
    "histogram.weights": _W,
    "histogram.normalization": "\"count\" (default), \"probability\" (heights sum to 1) or \"density\" (areas sum to 1)",
    "histogram.range": "(lo, hi) of the bins (default: the data range); observations outside are reported as excluded weight",
    "histogram.color": "fill color of the bars",
    "histogram2d.bins": "bins per axis: an integer, or a pair (x bins, y bins), each an integer or a list of edges",
    "histogram2d.weights": _W,
    "histogram2d.normalization": "\"count\" (default), \"probability\" or \"density\"",
    "histogram2d.xrange": "(lo, hi) of the x bins (default: the data range)",
    "histogram2d.yrange": "(lo, hi) of the y bins (default: the data range)",
    "ecdf.weights": _W,
    "ecdf.survival": "plot the survival function 1 - F instead of the distribution F",
    "kde.weights": _W,
    "kde.bandwidth": _BW_SILVERMAN,
    "kde2d.bandwidth": "Gaussian kernel bandwidth used on both axes (default: sigma n^(-1/6) for each axis)",
    "kde2d.resolution": "grid points per axis (16 to 64)",
    "kde2d.contours": "draw contour lines instead of a density",
    "violin.labels": _CAT,
    "violin.bandwidth": _BW_SILVERMAN,
    "hexbin.gridsize": "number of hexagons across the x range (2 to 64)",
    "hexbin.weights": _W,
    "bar.labels": _CAT,
    "bar.mode": "\"grouped\" (side by side, default), \"stacked\" or \"normalized\" (stacked, every category scaled to sum 1; nonnegative data)",
    "bar.horizontal": "draw horizontal bars",
    "box.labels": _CAT,
    "box.color": "stroke color of the boxes, whiskers and medians",
    "pie.labels": _CAT,
    "pie.donut": "inner radius as a fraction of the outer radius, 0 <= donut < 0.9 (0: a full pie)",
    "correlation.labels": "column labels shown on both axes (default \"1\", \"2\", ...; a dict input supplies them)",
    "covariance_ellipse.sigma": "the ellipse is the sigma contour of the sample covariance (0 < sigma <= 10); no distributional confidence is claimed",
    "rug.height": "length of the rug ticks in y units",
    "qq.reference": "reference observations whose quantiles are compared (default: the standard normal model)",
    "qq.model": "\"normal\", the only model, used when no reference is given",
    "pp.reference": "reference observations whose empirical distribution is compared (default: the standard normal model)",
    "pp.model": "\"normal\", the only model, used when no reference is given",
    "mosaic.row_labels": "labels of the rows, recorded in the figure metadata",
    "mosaic.column_labels": "labels of the columns, recorded in the figure metadata",
    # time, coordinates, relations, maps
    "time_series.timezone": _TZ,
    "timeline.timezone": _TZ,
    "ohlc.timezone": _TZ,
    "ohlc.candlestick": "draw candle bodies between open and close (False: open and close ticks)",
    "calendar_heatmap.colors": _PAL,
    "ternary.labels": "labels of the three vertices",
    "ternary.joined": _JOINED,
    "radar.labels": "axis labels (default \"1\", \"2\", ...)",
    "radar.ranges": "(lo, hi) per axis (default: (0, max(1, largest value)))",
    "parallel.labels": "axis labels (default \"1\", \"2\", ...)",
    "parallel.ranges": "(lo, hi) per axis (default: the data range of each axis)",
    "smith.reference": "reference impedance Z0 > 0; impedances z are drawn at Gamma = (z/Z0 - 1)/(z/Z0 + 1)",
    "smith.joined": _JOINED,
    "graph.positions": "mapping node -> (x, y); required unless layout=\"circle\"",
    "graph.layout": "\"circle\", the automatic layout used when no positions are given",
    "graph.directed": "draw the edges as arrows",
    "tree.root": "the root node (default: the unique node without a parent)",
    "tree.labels": "mapping node -> display label (default: the node itself)",
    "dendrogram.labels": "leaf labels (default \"0\", \"1\", ...)",
    "sankey.labels": "mapping node -> display label (default: the node itself)",
    "chord.labels": "group labels (default \"1\", \"2\", ...)",
    "project.projection": "\"identity\", \"equirectangular\" (degrees, unchanged) or \"mercator\" (Web Mercator, metres)",
    "project.inverse": "map Web Mercator metres back to degrees (only with projection=\"mercator\")",
    "spatial.projection": "\"identity\", \"equirectangular\" or \"mercator\" (Web Mercator)",
    "spatial.values": "mapping feature id -> number for the color scale",
    "spatial.value_key": "property of each feature read as its value when `values` is not given",
    "spatial.colors": _PAL,
    "choropleth.values": "mapping feature id -> number for the color scale (give this or value_key)",
    "choropleth.value_key": "property of each feature read as its value when `values` is not given",
    # complex analysis
    "complex_lab.path": "the initial path as a list of complex points (default: the unit circle through 16 vertices; required for a GPL/HPL adapter, starting at its seed base)",
    "complex_lab.closed": "the path is a closed loop",
    "complex_lab.sheet": "starting sheet of the branch points (|sheet| <= 16; 0 for a function without branch points)",
    "complex_lab.cut_angle": "angle of the principal branch cuts (default -pi, the negative real axis); fixed for GPL/HPL adapters",
    "complex_lab.cursor": "index of the path vertex where the value cursor starts",
    "complex_lab.scan": "show the numerical zero/pole scan (default: on for native functions without branch points)",
    "complex_lab.xrange": "(lo, hi) of the visible real axis",
    "complex_lab.yrange": "(lo, hi) of the visible imaginary axis",
    "complex_lab.resolution": "cells per axis of the background field",
    "complex_lab.scan_resolution": "cells per axis of the zero/pole scan",
    "complex_lab.parameters": _PARAMS + " (not allowed with a GPL/HPL adapter)",
    "gpl_continuation.base": "seed point at which the core evaluates G and its suffixes; it must avoid every letter",
    "hpl_continuation.base": "seed point at which the core evaluates the HPL and its suffixes; it must avoid 0 and +-1",
    # 3D
    "surface.x": "x range: " + _RANGE,
    "surface.y": "y range: " + _RANGE,
    "surface.resolution": "grid points per axis",
    "surface.variable_x": "the native symbol used as x (default: the free symbol named x)",
    "surface.variable_y": "the native symbol used as y (default: the free symbol named y)",
    "surface.label": "legend label (default: the LaTeX form of the expression)",
    "parametric3d.t": "parameter range: " + _RANGE,
    "parametric3d.resolution": "samples along the curve",
    "parametric3d.label": "legend label (LaTeX allowed)",
    "parametric_surface.u": "range of the first parameter: " + _RANGE,
    "parametric_surface.v": "range of the second parameter: " + _RANGE,
    "parametric_surface.resolution": "grid points per parameter axis",
    "parametric_surface.variable_u": "the native symbol used as u (default: the free symbol named u)",
    "parametric_surface.variable_v": "the native symbol used as v (default: the free symbol named v)",
    "parametric_surface.label": "legend label (LaTeX allowed)",
    "list_plot3d.ids": "point identities, one per point (default \"0\", \"1\", ...)",
    "mesh.ids": "face identities, one per face (default \"0\", \"1\", ...)",
    "camera3d.projection": "\"perspective\" or \"orthographic\"",
    "camera3d.position": "camera position in normalized scene units",
    "camera3d.target": "the point the camera looks at",
    "camera3d.up": "the up direction of the view (default: +z)",
    "camera3d.zoom": "zoom factor (1: the scene fits the view)",
    "camera3d.fov": "vertical field of view in degrees (perspective projection)",
    "light3d.kind": "\"ambient\", \"directional\" or \"point\"",
    "light3d.color": "light color",
    "light3d.intensity": "intensity factor",
    "light3d.position": "position of a point light, or the point a directional light shines from, in normalized scene units",
    "clip_plane.normal": "normal of the plane (normalized); the kept half-space is normal . p >= offset",
    "clip_plane.offset": "offset of the plane along the normal",
    "clip_plane.enabled": "the plane is active when the figure opens (it can be toggled in the viewer)",
    "clip_plane.clip": "cut away the half-space normal . p < offset",
    "clip_plane.section": "draw the section where the plane cuts meshes",
    "clip_plane.color": "color of the section",
    "rotate3d.axis": "rotation axis (nonzero; it is normalized)",
    "scale3d.y": "scale factor along y (default: x, a uniform scale when z is also omitted)",
    "scale3d.z": "scale factor along z (default: x, a uniform scale when y is also omitted)",
    "sphere.center": "center of the sphere",
    "sphere.radius": "radius of the sphere",
    "cuboid.lower": "corner with the smallest coordinates",
    "cuboid.upper": "corner with the largest coordinates",
    "cylinder.start": "center of the first end face",
    "cylinder.end": "center of the second end face",
    "cylinder.radius": "radius of the cylinder",
    "cone.start": "start point of the axis",
    "cone.end": "end point of the axis",
    "cone.radius": "radius of the cone",
    "text3d.math": _MATH,
    "text3d.occlude": "hide the label when scene geometry is in front of it",
    "text3d.font_size": "font size in pixels",
    # large data
    "large_heatmap.x": "(lo, hi) of the grid along x",
    "large_heatmap.y": "(lo, hi) of the grid along y",
    "large_heatmap.colors": _PAL,
    "large_heatmap.color_range": "(lo, hi) of the color scale (default: the range of the values)",
    "large_list_plot.mode": "\"scatter\" (default) or \"line\" (x must be nondecreasing)",
    "large_list_plot.label": "legend label (LaTeX allowed)",
    "large_list_plot.color": "color of the markers or the line",
    "large_list_plot.xrange": "(lo, hi) of the x axis (default: from the data)",
    "large_list_plot.yrange": "(lo, hi) of the y axis (default: from the data)",
    "unpack_data.plot": "index of the packed plot in the figure",
    # algebra and proof diagrams
    "expression_graph.max_nodes": "largest number of DAG nodes drawn, 1 to 256",
    "tensor_network.canonical": "add a frame with the core's canonical index form (canonicalize_indices)",
    "tensor_network.symmetry": "(term, factor): add one frame per slot permutation of that factor's symmetry group (at most 16)",
    "diagram_source.graph": "index of the graph in the figure whose source is restored",
    "diagram_source.spaces": "mapping space id -> IndexSpace, to restore tensors over the original index spaces",
    "diagram_source.heads": "mapping head id -> tensor head, to restore tensors with the original heads",
    "rewrite_step.rule": "label of the transformation (at most 256 characters)",
    "rewrite_step.certificate": "tensor identity certificate entries; checked by tensor.check_certificate (TensorExpr endpoints)",
    "rewrite_step.action": "a native action (as for apply_action) that the core replays to check the step",
    "rewrite_step.elapsed_ms": "recorded duration of the step in milliseconds (nonnegative)",
    "rewrite_step.conditions": "side conditions shown with the step (expressions)",
    "rewrite_step.cost_before": "recorded cost of the expression before the step (a finite number)",
    "rewrite_step.cost_after": "recorded cost of the expression after the step (a finite number)",
    "rewrite_diff.rule": "label of the comparison (at most 256 characters)",
    "rewrite_diff.action": "a native action (as for apply_action) that the core replays to check the pair",
    "rewrite_diff.certificate": "tensor identity certificate entries; checked by tensor.check_certificate (TensorExpr endpoints)",
}


def _fill_option_texts(entries):
    import build_reference as _br
    for e in entries:
        short = e.name[4:] if e.name.startswith("viz.") else e.name
        try:
            options = _br.auto_options(e)
        except Exception:  # noqa: BLE001 - a record without a resolvable implementation keeps its options
            continue
        for opt, o in options.items():
            if len(o.get("doc") or "") >= 8:
                continue
            text = VIZ_OPTION_TEXT.get(f"{short}.{opt}") or VIZ_OPTION_TEXT.get(opt)
            if text:
                prev = e.options.get(opt)
                e.options[opt] = dict(prev, doc=text) if isinstance(prev, dict) else {"doc": text}


_fill_option_texts(ENTRIES)


# ---------------------------------------------------------------------------------------------- related links, details
# Records without hand-written related functions link to their neighbours in the guide section (the functions of the
# same family); generated records take their details from the implementation's docstring when it has one.

def _complete_records(entries):
    import inspect as _inspect
    names = {e.name for e in entries}
    for e in entries:
        if not e.related:
            for _, section in _SECTIONS:
                if e.name in section:
                    i = section.index(e.name)
                    near = sorted((n for n in section if n != e.name and n in names),
                                  key=lambda n: (abs(section.index(n) - i), section.index(n)))
                    e.related = near[:5]
                    break
        if not e.details and e.name.startswith("viz."):
            import wolfsymb.viz as _viz
            obj = getattr(_viz, e.name[4:], None)
            doc = _inspect.getdoc(obj) if obj is not None else None
            if doc and not (_inspect.isclass(obj) and doc.startswith(obj.__name__ + "(")):
                e.details = [" ".join(p.split()) for p in doc.split("\n\n") if p.strip()]


_LP = ("Built on `viz.list_plot`: extra keyword options set the series style (`color`, `label`, `ids`, `marker_size`, "
       "...) and the figure (`title`, `xlabel`, `ylabel`, `width`, `height`, `theme`, scales and ticks).")
_SC = ("Drawn as a scene of primitives derived from the supplied data; extra keyword options are figure options such as "
       "`title`, `xlabel`, `ylabel`, `width`, `height` and `theme`. Each primitive carries its source values as metadata "
       "(shown on hover).")
_HM = ("Built on `viz.heatmap`: extra keyword options such as `norm`, `levels`, `show_colorbar`, `label`, `mask` and the "
       "figure options (`title`, `width`, `height`, `theme`, ...) apply.")
_FD = ("Sampled on a grid in the browser like `viz.density`: the field options (`x=`, `y=` ranges, `resolution`, `colors`, "
       "`color_range`, `norm`, `levels`, `show_colorbar`, `mask`, `parameters`) and the figure options apply. " + NATIVE)
_TRIANG = ("`viz.triangulation` with a fixed `mode`; `triangles` (index triples) default to a Delaunay triangulation of the "
           "(x, y) points; the options of `viz.triangulation` (`levels`, `colors`, `color_range`, `show_colorbar`) apply.")
_P2 = ("Every 2D primitive takes the style options `stroke`, `fill`, `width`, `opacity`, `dash`, `linecap`, `linejoin`, "
       "`size`, `font_size` (or `style=viz.style(...)`), and `id`, `name`, `transform` (a `viz.Transform`), `coordinates` "
       "(\"inherit\", \"data\", \"panel\" or \"pixel\"), `clip` (xmin, ymin, xmax, ymax) and `metadata` (a JSON object). "
       "Show primitives with `viz.graphics([...])` or add them to a figure with `fig.with_primitives(...)`.")
_P3 = ("Every 3D primitive takes `name`, `label`, `color`, `opacity`, `wireframe`, `size`, `width`, `transform` (a "
       "`viz.Transform3D`) and `metadata`; positions are in scene units. Show primitives with `viz.graphics3d([...])`.")
_T2 = "Compose transforms with `@` (`A @ B` applies B first); apply one with `transform=` or `Primitive.transformed(T)`."
_T3 = "Compose with `@` (`A @ B` applies B first); apply with `transform=` on 3D primitives and groups."
_PRED = ("Conditions are native predicates evaluated in the browser; combine them with `&`, `|` and `~`. They define "
         "`viz.region` plots and the `mask=` of field plots.")
_STEP = ("A step is checked only through a core operation: a tensor certificate (`tensor.check_certificate`) or the replay of "
         "a native action (`apply_action`); otherwise it is recorded as unverified. No trust flag can be set by hand; "
         "`viz.recheck_diagram` re-runs the checks in Python.")

_DETAILS = {
    "list_line": [_LP], "step": [_LP], "stem": [_LP + " Stems start at `baseline`."],
    "area": [_LP + " The area is filled down to `baseline`."], "band": ["Rows are (x, lower, upper). " + _LP],
    "bubble": [_LP], "list_polar": [_LP], "complex_list": [_LP], "quantile": [_LP], "qq": [_LP], "pp": [_LP],
    "residual": [_LP], "ecdf": [_LP], "survival": [_LP], "time_series": [_LP], "ternary": [_LP], "smith": [_LP],
    "covariance_ellipse": [_LP],
    "rug": [_SC], "violin": [_SC], "hexbin": [_SC], "mosaic": [_SC], "ohlc": [_SC], "calendar_heatmap": [_SC],
    "radar": [_SC], "parallel": [_SC], "dendrogram": [_SC], "chord": [_SC],
    "tree": ["Built on `viz.graph` with a layered layout (leaves spaced evenly, parents centred over their children). " + _SC],
    "sparsity": [_HM], "list_contourf": [_HM], "kde2d": [_HM], "correlation": [_HM], "histogram2d": [_HM],
    "density_histogram": ["`viz.histogram2d(..., normalization=\"density\")`. " + _HM], "complex_heatmap": [_HM],
    "joint_plot": ["A grid document: the scatter plot (extra keyword options go to `viz.list_plot`) and the histograms of "
                   "the x and y values."],
    "stacked_area": ["Each series is a `viz.band` between the running totals; extra keyword options go to every band."],
    "choropleth": ["`viz.spatial` with a color scale: give `values` (feature id -> number) or `value_key` (a feature "
                   "property); the options of `viz.spatial` apply."],
    "stream_density": [_FD], "lic": [_FD], "complex_density": [_FD], "complex_contour": [_FD], "complex_grid": [_FD],
    "complex_parametric": ["The image of the real parameter interval `t=(t, lo, hi)` under a complex expression, as a "
                           "curve in the plane. " + NATIVE],
    "triangulation": ["Points are (x, y, value). " + _TRIANG.replace("`viz.triangulation` with a fixed `mode`; ", "")],
    "tripcolor": [_TRIANG], "tricontour": [_TRIANG], "tricontourf": [_TRIANG],
    "list_isosurface": ["A supplied uniform scalar grid in [z][y][x] order (`None` marks missing samples); options as for "
                        "`viz.list_volume_plot`."],
    "list_slice_plot": ["A supplied uniform scalar grid in [z][y][x] order (`None` marks missing samples); options as for "
                        "`viz.list_volume_plot` (resolution 32 by default)."],
    "Primitive": ["Primitives are immutable: `with_style(...)` and `transformed(T)` return new primitives. " + _P2],
    "point": [_P2], "line": [_P2], "arrow": [_P2], "polygon": [_P2], "rectangle": [_P2], "circle": [_P2],
    "ellipse": [_P2], "disk": [_P2], "bezier": [_P2], "text": [_P2], "group": ["Children inherit the group's style, "
                                                                                "transform, clip and coordinate frame. " + _P2],
    "style": ["Unspecified properties inherit from the containing group. Colors are hexadecimal or named; widths and "
              "sizes are in screen pixels."],
    "translate": [_T2], "scale": [_T2],
    "Condition": [_PRED], "lt": [_PRED], "le": [_PRED], "gt": [_PRED], "ge": [_PRED], "eq": [_PRED],
    "Slider": ["Made by `slider(minimum, maximum, value=..., step=...)`; used as a value in `parameters=`."],
    "Selector": ["Made by `viz.selector(values, labels=..., value=...)`; used as a value in `parameters=`."],
    "ColorBar": ["Made by `viz.colorbar(minimum, maximum, label=..., colors=..., panels=...)`; passed to `viz.grid` and "
                 "`viz.inset` through `colorbars=`."],
    "Transform3D": [_T3], "translate3d": [_T3], "rotate3d": [_T3], "scale3d": [_T3],
    "Primitive3D": [_P3], "point3d": [_P3], "line3d": [_P3], "arrow3d": [_P3], "sphere": [_P3], "cuboid": [_P3],
    "cylinder": [_P3], "cone": [_P3], "polygon3d": [_P3], "text3d": [_P3], "group3d": [_P3],
    "list_plot3d": ["Points are (x, y, z); `name`, `label`, `color`, `opacity`, `size`, `metadata` and `transform` style the "
                    "point cloud, the other options go to `viz.graphics3d`."],
    "DiagramStep": [_STEP], "rewrite_diff": [_STEP], "proof_history": [_STEP],
}


_complete_records(ENTRIES)
for _e in ENTRIES:
    if not _e.details and _e.name.startswith("viz.") and _e.name[4:] in _DETAILS:
        _e.details = list(_DETAILS[_e.name[4:]])
