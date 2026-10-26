# slider

> `slider(lower, upper)`  
> a bounded numeric control, starting at lower.
>
> `slider(lower, upper, value)`  
> starting at value.
>
> `slider(lower, upper, value, step)`  
> with a step.
>
> `viz.slider(lower, upper, value=None, step=None)  # Python`  
> the same, `wolfsymb.viz.slider`.

*Module:* `wolfsymb`

## Details

- A slider is a value; it does nothing until it is the value of a parameter: `plot(sin(a x), {x, 0, 6}, "parameters" -> {a -> slider(1, 3, 2)})`, or in Python `parameters={a: viz.slider(1, 3, value=2)}`. The page then offers the control and re-evaluates the plot locally in the browser, with no kernel.
- Bounds and values are converted to float64; the bounds must be finite and lower < upper; the value must lie between them. Parameters are keyed by native symbols (identity and context, not the printed name); a fixed number instead of a slider (`a -> 2`) gives a constant.
- Compatible parameters share one control across `overlay`, `grid` and `inset`; a reused symbol with different bounds is an error (use `shared_parameters=False` to isolate). Discrete choices: `viz.selector`; draggable parameter pairs: `viz.locator`; sweeps: `viz.animate`.
- Mathematica: `Slider` is a control; here it is a data value, like the controls of `Manipulate`.

## Examples

### Basic examples

```ws
slider(0, 1)
slider(1, 3, 2, 1/2)
```
```text
Slider(minimum=0.0, maximum=1.0, value=0.0, step=None)
Slider(minimum=1.0, maximum=3.0, value=2.0, step=0.5)
```

```python
viz.slider(0, 2, value=1, step=0.5)
```
```text
= Slider(minimum=0.0, maximum=2.0, value=1.0, step=0.5)
```

### Scope

```ws
f := plot(sin(a x), {x, -6, 6}, "parameters" -> {a -> slider(1/5, 3, 1)})
f
```
```text
Figure(wolfsymb.visual/1, 840×500, b05ce83a773a)
```

```python
fig = viz.explore(sin(a*x), x=(-6, 6), parameters={a: viz.slider(0.2, 3, value=1)})
fig.spec.to_dict()['inputs']
```
```text
= [{'id': 'f11c7b0704b5ce6ae23ac4010bb4ef55d85061b1d17b12e7733b625f62ef2510', 'latex': 'x', 'name': 'x'}, {'context_hash': 'ctx:e603fb8652fd524e', 'fixed': False, 'id': 'a72cfe1484ce00b749c4f12446819365d96b3dc4d6d48bb58c7385b0888f91eb', 'latex': 'a', 'max': 3.0, 'min': 0.2, 'name': 'a', 'step': None, 'value': 1.0}]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `value` |  | `None` | initial value (default: the minimum); with `step` it must lie on the step grid |
| `step` |  | `None` | step of the control (positive); None (default): a continuous slider |

## Related functions

[`explore`](explore.md) · [`viz.selector`](viz.selector.md) · [`viz.locator`](viz.locator.md) · [`viz.animate`](viz.animate.md) · [`plot`](plot.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
