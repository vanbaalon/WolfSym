# viz.hyper_certainty

> `viz.hyper_certainty(hp)`  
> log10 of the relative ball radius at the knots of the path.

*Module:* `wolfsymb.viz`

## Details

- The ball radii come from the certified transport at the knots of a HyperPath (viz.hyper_path).
- Returns a Figure (`save('name.html')`, `show()`, `to_svg()`, `spec.to_dict()`).

## Examples

### Basic examples

```python
viz.hyper_certainty(viz.hyper_path(F, samples=4))
```
```text
= Figure(wolfsymb.visual/4, 760×360, 846c8024ecac)
```

### Options

```python
viz.hyper_certainty(viz.hyper_path(F, samples=4), title='radius', width=700, height=300)
```
```text
= Figure(wolfsymb.visual/4, 700×300, 8e3a25887e87)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `title` |  | `None` | the figure title (None: generated from F) |
| `width` |  | `760` | the figure width in pixels |
| `height` |  | `360` | the figure height in pixels |

## Related functions

[`viz.hyper_path`](viz.hyper_path.md)

## Guides

[Hypergeometric functions: fast batches, plots and visual analysis](guide-hypergeometric-visual.md)
