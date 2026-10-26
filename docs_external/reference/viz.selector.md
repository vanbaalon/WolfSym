# viz.selector

> `viz.selector(values, labels=None, value=None)`  
> a finite numeric choice control.

*Module:* `wolfsymb.viz`

## Details

- Used like `viz.slider` in `parameters={a: viz.selector(...)}`. The default value is the first.

## Examples

### Basic examples

```python
viz.selector([1, 2, 4], labels=['one', 'two', 'four'])
```
```text
= Selector(minimum=1.0, maximum=4.0, value=1.0, step=None, choices=({'value': 1.0, 'label': 'one'}, {'value': 2.0, 'label': 'two'}, {'value': 4.0, 'label': 'four'}))
```

### Options

```python
viz.selector([1, 2, 4], labels=['one', 'two', 'four'], value=2)
```
```text
= Selector(minimum=1.0, maximum=4.0, value=2.0, step=None, choices=({'value': 1.0, 'label': 'one'}, {'value': 2.0, 'label': 'two'}, {'value': 4.0, 'label': 'four'}))
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `labels` |  | `None` | display labels of the choices, one per value (default: the values) |
| `value` |  | `None` | initially selected value (default: the first value) |

## Related functions

[`slider`](slider.md) · [`viz.animate`](viz.animate.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
