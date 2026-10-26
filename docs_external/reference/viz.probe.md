# viz.probe

> `viz.probe(x, y, *, name='Probe')`  
> A pinned data coordinate (x, y); its values are recomputed from the local program.

*Module:* `wolfsymb.viz`

## Details

- Pin a data coordinate; recompute its values from the current local program.

## Examples

### Basic examples

```python
viz.probe(1, 0)
```
```text
= {'id': 'Probe', 'x': 1.0, 'y': 0.0}
```

### Options

```python
viz.probe(1, 0, name='P')
```
```text
= {'id': 'P', 'x': 1.0, 'y': 0.0}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `name` |  | `'Probe'` | the display name of the result |

## Related functions

[`viz.locator`](viz.locator.md) · [`viz.animate`](viz.animate.md) · [`viz.Selector`](viz.Selector-class.md) · [`viz.selector`](viz.selector.md) · [`viz.Slider`](viz.Slider.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
