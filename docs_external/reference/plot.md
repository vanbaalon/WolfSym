# plot

> `plot(f, {x, a, b})`  
> the curve y = f(x) over [a, b], as a figure.
>
> `plot({f, g, ...}, {x, a, b})`  
> several curves in one figure.
>
> `plot[x : a .. b](f)`  
> the same, with the range as a binder (one variable, one body).
>
> `plot(f, {x, a, b}, "title" -> t, ...)`  
> with options as string rules.
>
> `plot(f, x=(a, b), ...)  # Python`  
> the Python function `wolfsymb.plot` (`viz.plot`): keyword options.
>
> `plot(f, variable=x, domain=(a, b), parameters={p: viz.slider(lo, hi)})  # Python`  
> an explicit variable and controls.

*Module:* `wolfsymb`

## Details

- A range is `{x, a, b}` (also `list(x, a, b)`); a native range such as `{x, 0, 2 pi}` takes exact bounds (`pi`, fractions), converted to float64. The variable is bound for the expression only: an existing value of `x` in the script is not used and not changed.
- Script options that apply: `"title"`, `"xlabel"`, `"ylabel"`, `"labels"` (a list, one label per curve), `"width"`, `"height"`, `"theme"` (`"paper"`, `"explore"`, `"talk"`, `"dark"`), `"quality"` (`"adaptive"` or `"preview"`), `"yrange"` (a two-element list), `"parameters"` (a list of rules `p -> slider(lo, hi, value)` or `p -> number`).
- Supported mathematics: real constants, sums, products, real powers, `sin`, `cos`, `tan`, `exp`, `log`, `abs`, inverse trigonometric and hyperbolic functions, and the real helpers `floor`, `ceil`, `sign`, `min`, `max`, piecewise. An unsupported head is an error, never a callback or a kernel call: special functions (Bessel, `gamma`, `erf`, elliptic, `zeta`, ...) and `sec`, `csc`, `cot`, `sech`, `csch`, `coth` have no browser evaluator (write `1/cos(x)`, or use `samplePlot` / `sample_plot` for core Arb samples). A single hypergeometric head (2F1, 1F1, U, 0F1, pFq) without parameters is sampled in Python by the FP64 fast path instead (`viz.hyper_plot`).
- Singular points: reciprocal, log and power guards kept in the expression split the curve; sign changes found numerically split it too. A hollow marker is an excluded point with an estimated finite limit (not a certified removable singularity); amber bands and gaps mark unresolved intervals. `fig.diagnostics()` lists samples, exclusions and warnings. Values with |y| > 1e100 are omitted.
- Samples are float64 and adaptive; they cannot certify topology or the identity of two curves. Applying `cancel` to `(x^2 - 1)/(x - 1)` first discards its restriction `x != 1`; pass `exclusions=[1]` to keep the hole.
- The value is a `Figure`; the echo is `Figure(<schema>, <width>x<height>, <hash>)` (the hash identifies the specification). It is stored in the script's figure list (at most 64 per script, used by `wolfsymb run --figures` and `--md`).
- Mathematica: `Plot[f, {x, a, b}]`; `PlotLabel`, `AxesLabel`, `PlotLegends`, `PlotRange` become `title`, `xlabel`/`ylabel`, `labels`, `yrange`; `PlotStyle`, `Filling` and `Exclusions -> Automatic` have no option here (exclusions are detected from the expression).

## Examples

### Basic examples

```ws
f := plot(sin(x), {x, 0, 2 pi})
f
```
```text
Figure(wolfsymb.visual/1, 840×500, caf23fde40b2)
```

```python
fig = viz.plot(sin(x), x=(0, 6))
d = fig.spec.to_dict()
(d['schema'], len(d['layers']), d['domain'])
```
```text
= ('wolfsymb.visual/1', 1, [0.0, 6.0])
```

### Scope

```ws
plot({sin(x), cos(x)}, {x, 0, 2 pi}, "labels" -> {"sin", "cos"})
plot(sin(a x), {x, 0, 6}, "parameters" -> {a -> slider(1, 3, 2)})
plot(1/x, {x, -2, 2}, "yrange" -> {-5, 5}, "title" -> "pole")
plot(sin(x), {x, 0, 6}, "theme" -> "dark", "width" -> 600, "height" -> 300)
```
```text
Figure(wolfsymb.visual/1, 840×500, 0b2f82a98d67)
Figure(wolfsymb.visual/1, 840×500, 796e96ae4957)
Figure(wolfsymb.visual/1, 840×500, 03f8c3d30cc0)
Figure(wolfsymb.visual/1, 600×300, 4cd243fd782b)
```

```python
fig = viz.plot((x*x - 1)/(x - 1), x=(-3, 3))
fig.diagnostics()['layers'][0]['exclusions']
```
```text
= [1]
```

### Options

```python
fig = viz.plot(sin(x), x=(0, 6), xlabel='t', ylabel='y', labels=['sine'], theme='dark', width=600, height=300)
d = fig.spec.to_dict()
(d['xlabel'], d['ylabel'], d['theme'], (d['width'], d['height']), d['layers'][0]['label'])
```
```text
= ('t', 'y', 'dark', (600, 300), 'sine')
```

```python
fig = viz.plot(sin(x), variable=x, domain=(1, 5), yrange=(-2, 2), quality='preview', exclusions=(3,))
d = fig.spec.to_dict()
(d['domain'], d['yrange'], d['quality'], d['layers'][0]['exclusions'])
```
```text
= ([1.0, 5.0], [-2.0, 2.0], 'preview', [3.0])
```

```python
ticks = {'x': [[1, 'one'], [10, 'ten']]}
fig = viz.plot(a*x, x=(1, 10), parameters={a: viz.slider(0, 3, value=1)}, xscale='log', yscale='log', ticks=ticks, units={'x': 's'})
d = fig.spec.to_dict()
(d['scales'], d['ticks'], d['units'], [i['name'] for i in d['inputs']])
```
```text
= ({'x': {'type': 'log'}, 'y': {'type': 'log'}}, {'x': [[1, 'one'], [10, 'ten']]}, {'x': 's'}, ['x', 'a'])
```

### Properties and relations

A range binder shadows an existing value only inside the expression.


```ws
u := 17
g := plot[u : -3 .. 3](sin(u))
check(u = 17)
g
```
```text
  ✓ check(u = 17)
Figure(wolfsymb.visual/1, 840×500, 17c10524d3aa)
```

The same figure from Python and from the script has the same specification.


```python
from wolfsymb.script import run_text
import io
out = io.StringIO()
run_text('f := plot(sin(x), {x, 0, 6}, "title" -> "s")\nf\n', out=out)
g = viz.plot(sin(x), x=(0, 6), title='s')
repr(g) in out.getvalue()
```
```text
= True
```

### Possible issues

```python
# raises: a repeated or unknown option is refused.
from wolfsymb.script import run_text
import io
run_text('plot(sin(x), {x, 0, 6}, "title" -> "a", "title" -> "b")\n', out=io.StringIO())
```
```text
! ScriptError: <script>:1: plot options must be distinct supported string rules, e.g. "title" -> "sine"
  in: plot(sin(x), {x, 0, 6}, "title" -> "a", "title" -> "b")
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `variable` |  | `None` | the plot variable (a native symbol; keeps assumptions); default: the name of the range keyword |
| `domain` |  | `None` | (lo, hi) of the variable, with `variable=` |
| `parameters` |  | `None` | a mapping symbol -> `viz.slider(...)`, `viz.selector(...)` or a fixed number |
| `exclusions` |  | `'()'` | x values to exclude, for restrictions lost in an earlier simplification |
| `title` |  | `''` | figure title (LaTeX allowed) |
| `xlabel` |  | `None` | x axis label |
| `ylabel` |  | `'f(x)'` | y axis label |
| `labels` |  | `None` | a list of curve labels (LaTeX allowed) |
| `theme` |  | `'paper'` | "paper", "explore", "talk" or "dark" |
| `quality` |  | `'adaptive'` | "adaptive" (default) or "preview" (the lower sampling budget) |
| `width` |  | `840` | figure width in pixels |
| `height` |  | `500` | figure height in pixels |
| `yrange` |  | `None` | (lo, hi) of the y axis (default: from the samples) |
| `xscale` |  | `'linear'` | "linear", "log", "symlog" or a descriptor such as {'type': 'symlog', 'threshold': 2} |
| `yscale` |  | `'linear'` | as xscale |
| `ticks` |  | `None` | explicit ticks {'x': [[value, label], ...]} |
| `units` |  | `None` | display metadata only: no dimensional checking |

## Conventions

- a range is {x, a, b} in scripts and x=(a, b) in Python
- the Python call returns a Figure; nothing is rendered until show/save

## Related functions

[`plot3d`](plot3d.md) · [`parametricPlot`](parametricPlot.md) · [`samplePlot`](samplePlot.md) · [`explore`](explore.md) · [`viz.parametric`](viz.parametric.md) · [`gridPlot`](gridPlot.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
