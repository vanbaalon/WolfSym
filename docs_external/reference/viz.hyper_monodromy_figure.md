# viz.hyper_monodromy_figure

> `viz.hyper_monodromy_figure(F, around)`  
> the certified monodromy matrix around a singular point, entries recognized where they are exact, radii in the metadata.

*Module:* `wolfsymb.viz`

## Details

- Entries are shown as midpoints, recognized as rationals or rational multiples of 2πi (to 1e−9) where they are; the radii are in the metadata. `basis`: 'local' (Frobenius basis at the point) or 'jets' (at the base point).
- Returns a Figure (`save('name.html')`, `show()`, `to_svg()`, `spec.to_dict()`).

## Examples

### Basic examples

```python
fig = viz.hyper_monodromy_figure(F, 1)
[n['text'] for n in fig.spec.to_dict()['scene'] if n['metadata'].get('kind') == 'monodromy_entry']
```
```text
= ['1', '2\\pi i', '0', '1']
```

```python
# non-resonant: e^(2 pi i (c - a - b)) on the diagonal
[n['text'] for n in viz.hyper_monodromy_figure(G, 1).spec.to_dict()['scene'] if n['metadata'].get('kind') == 'monodromy_entry']
```
```text
= ['1', '0', '0', 'e^{2\\pi i\\cdot 5/12}']
```

### Options

```python
viz.hyper_monodromy_figure(F, 0, basepoint=rational(1, 2), basis='jets', digits=15, title='around 0').spec.to_dict()['data_context']['matrix'][0][0]
```
```text
= [1.0, 2.047314276834537e-53, 1.979937792122249e-40]
```

### Scripts

```ws
t = hyperMonodromyPlot(hypergeometric2F1(1/3, 1/2, 5/4, z), 1)
```
```text
t = Figure(wolfsymb.visual/2, 840×500, 88205e313464)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `basepoint` |  | `None` | the exact base point of the loops (default: 1/2 for the points 0 and 1) |
| `basis` |  | `'local'` | ``basis``: "local" (Frobenius basis at the point) or "jets" (at the base point). |
| `digits` |  | `20` | correct significant digits of numerical results |
| `title` |  | `None` | the figure title (None: generated from F) |

## Related functions

[`hypergeom.hyper_monodromy`](hypergeom.hyper_monodromy.md)

## Guides

[Hypergeometric functions: fast batches, plots and visual analysis](guide-hypergeometric-visual.md)
