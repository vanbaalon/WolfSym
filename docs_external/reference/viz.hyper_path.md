# viz.hyper_path

> `viz.hyper_path(F, path)`  
> F continued along a ContinuationPath: certified knots, a dense FP64 curve, the winding word and the sheet of the end germ (a HyperPath).

*Module:* `wolfsymb.viz`

## Details

- Default path: a loop around the branch point (z = 1 for q+1Fq from 1/2, z = 0 for U from 1).
- Fields: points, knot_s, knot_values, knot_radius, knot_relative, s, z, values, word, word_latex, sheet, germ, start, dense_mismatch; `end_value`, `to_dict()`.

## Examples

### Basic examples

```python
hp = viz.hyper_path(F)
hp.word, hp.sheet, hp.end_value
```
```text
= (((1, 1),), Sheet(z = 1/2, g[1]), (1.3862943611198906-12.566370614359172j))
```

```python
# one positive loop around z = 1 adds -2 pi i / z0 = -4 pi i
abs(hp.end_value - (2*np.log(2) - 4j*np.pi))
```
```text
= 0.0
```

### Options

```python
hp = viz.hyper_path(G, ContinuationPath.to(2, start=rational(1, 2), passing='above_1'), digits=25, samples=6)
hp.end_value, hp.knot_relative.max()
```
```text
= ((1.0930912348251107+0.4778112703322094j), np.float64(8.868532879926997e-35))
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` |  | `20` | correct significant digits of numerical results |
| `samples` |  | `10` | Continue F along ``path`` (a ContinuationPath or a list of exact points; default: a loop around the branch point) and return a HyperPath: the principal germ at the first point is carried vertex by vertex by the engine's certified Taylor transport (one transition per segment, the jet as a column of Arb balls), and a dense FP64 RK4 curve with ``samples`` points per segment starts from each knot's midpoint jet. |

## Algorithms and credits

- Knots of a path: the principal germ at the first vertex (hyper_germ), then the certified transition matrix of
  each segment (cpp/holonomic Taylor transport with majorant tail bounds) applied to the jet in exact ball
  arithmetic; the dense curve between knots is an FP64 RK4 integration of the ODE started at each knot.
- Sheets: F_k(z) = e₀ Φ(b → z) T^k Y_F(b) with the certified jet monodromy T at the base point b and the FP64
  fundamental matrix Φ along the segment b → z, over the plane slit along the rays from the singular points away
  from b (for 2F1 at b = 1/2: the principal cuts).
- Winding words: the reduced word of ray crossings (hypergeom.ContinuationPath.word).

## Related functions

[`viz.hyper_plane`](viz.hyper_plane.md) · [`hypergeom.hyper_continue`](hypergeom.hyper_continue.md)

## Guides

[Hypergeometric functions: fast batches, plots and visual analysis](guide-hypergeometric-visual.md)
