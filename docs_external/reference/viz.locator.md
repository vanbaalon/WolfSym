# viz.locator

> `viz.locator(x, y, name="Locator")`  
> a draggable handle bound to two bounded parameters.

*Module:* `wolfsymb.viz`

## Details

- Both symbols must be parameters with `viz.slider` bounds in the figure. Add it with `fig.interact(locators=[...])`. At most 8 locators and 16 probes per panel.

## Examples

### Basic examples

```python
p, q = symbols('p q')
viz.locator(p, q, name='source')
```
```text
= Locator(x=p, y=q, name='source')
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `name` |  | `'Locator'` | the display name of the result |

## Related functions

[`viz.probe`](viz.probe.md) · [`slider`](slider.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
