# viz.hyper_plane

> `viz.hyper_plane(F, path)`  
> the complex plane of a germ: principal branch, singular points, cuts and the path with its winding word, segments colored by the certified radius.

*Module:* `wolfsymb.viz`

## Details

- Without `path` the default loop around the branch point is drawn (as viz.hyper_path).
- Returns a Figure (`save('name.html')`, `show()`, `to_svg()`, `spec.to_dict()`).

## Examples

### Basic examples

```python
fig = viz.hyper_plane(F, resolution=32)
[n['metadata'] for n in fig.spec.to_dict()['scene'] if n['metadata'].get('kind') == 'winding_word']
```
```text
= [{'kind': 'winding_word', 'sheet': 'z = 1/2, g[1]', 'word': [[1, 1]]}]
```

### Options

```python
hp = viz.hyper_path(F, digits=20, samples=4)
fig = viz.hyper_plane(F, x=(-1, 2.5), y=(-1.2, 1.2), resolution=24, component='phase',
                      digits=20, samples=4, tol=1e-9, threads=1, title='loop', hp=hp)
fig
```
```text
= Figure(wolfsymb.visual/4, 760×600, a8b08bedd78c)
```

### Scripts

```ws
q = hyperPlane(hypergeometric2F1(1/3, 1/2, 5/4, z))
```
```text
q = Figure(wolfsymb.visual/4, 760×600, 81945b2956c2)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `x` |  | `None` | the real-part range (min, max) of the sampled rectangle (default: around the path and the singular points) |
| `y` |  | `None` | the imaginary-part range (min, max) of the sampled rectangle (default: around the path and the singular points) |
| `resolution` |  | `72` | grid points per axis |
| `component` |  | `'phase'` | 'phase' (domain coloring, default), 'abs', 'logabs', 're', 'im' or 'arg' |
| `digits` |  | `20` | target digits of the certified knots; segments are green at >= digits, amber at >= 60% of them, red below |
| `samples` |  | `10` | FP64 points per path segment |
| `tol` |  | `1e-10` | relative tolerance of the fast path's error estimate; points above it are recomputed by Arb (default 1e-10) |
| `threads` |  | `None` | worker threads of the fast path (None: automatic for large batches) |
| `title` |  | `None` | the figure title (None: generated from F) |
| `hp` | HyperPath \| None | `None` | a precomputed HyperPath (viz.hyper_path) to draw instead of computing one |

## Algorithms and credits

- Knots of a path: the principal germ at the first vertex (hyper_germ), then the certified transition matrix of
  each segment (cpp/holonomic Taylor transport with majorant tail bounds) applied to the jet in exact ball
  arithmetic; the dense curve between knots is an FP64 RK4 integration of the ODE started at each knot.
- Sheets: F_k(z) = e₀ Φ(b → z) T^k Y_F(b) with the certified jet monodromy T at the base point b and the FP64
  fundamental matrix Φ along the segment b → z, over the plane slit along the rays from the singular points away
  from b (for 2F1 at b = 1/2: the principal cuts).
- Winding words: the reduced word of ray crossings (hypergeom.ContinuationPath.word).

## Related functions

[`viz.hyper_path`](viz.hyper_path.md) · [`viz.hyper_explorer`](viz.hyper_explorer.md)

## Guides

[Hypergeometric functions: fast batches, plots and visual analysis](guide-hypergeometric-visual.md)
