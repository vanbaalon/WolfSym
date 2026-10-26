# viz.hyper_explorer

> `viz.hyper_explorer(F, path)`  
> one linked document: plane with path, values, argument, certainty, sheets after loops and the monodromy matrix (and optionally Riemann sheets).

*Module:* `wolfsymb.viz`

## Details

- Panels: plane with path, values, argument, certainty, sheets and monodromy (when F has a branch point), Riemann sheets with riemann=True. One linked offline HTML document (`save('germ.html')`).

## Examples

### Basic examples

```python
doc = viz.hyper_explorer(F, resolution=24, samples=4)
[p['name'] for p in doc.spec.to_dict()['panels']]
```
```text
= ['plane', 'values', 'argument', 'certainty', 'sheets', 'monodromy']
```

### Options

```python
viz.hyper_explorer(G, ContinuationPath.circle(centre=1, through=rational(1, 2), vertices=8),
    around=1, loops=1, x=(-1, 2.5), y=(-1.2, 1.2), resolution=16, digits=15, samples=3,
    riemann=True, title='G', width=1000)
```
```text
= Figure(wolfsymb.visual/3, 1000×1704, 6181f7ee2b0f)
```

### Scripts

```ws
v = hyperExplorer(hypergeometric2F1(1/3, 1/2, 5/4, z))
```
```text
v = Figure(wolfsymb.visual/3, 1200×1294, b1143b374125)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `around` |  | `None` | the singular point for the sheets and monodromy panels (default: the branch point) |
| `loops` |  | `2` | loops k = -loops..loops in the sheets panel (default 2) |
| `x` |  | `None` | the real-part range (min, max) of the sampled rectangle of the plane panel |
| `y` |  | `None` | the imaginary-part range (min, max) of the sampled rectangle of the plane panel |
| `resolution` |  | `64` | grid points per axis |
| `digits` |  | `20` | correct significant digits of numerical results |
| `samples` |  | `10` | FP64 points per path segment |
| `riemann` |  | `False` | True adds the Riemann-sheet panel |
| `title` |  | `None` | the figure title (None: generated from F) |
| `width` |  | `1200` | the figure width in pixels |

## Related functions

[`viz.hyper_plane`](viz.hyper_plane.md) · [`viz.hyper_sheets`](viz.hyper_sheets.md)

## Guides

[Hypergeometric functions: fast batches, plots and visual analysis](guide-hypergeometric-visual.md)
