# viz.re_im

> `viz.re_im(f, x=(lo, hi))`  
> Re f(x) and Im f(x) of a complex expression of a real variable.

*Module:* `wolfsymb.viz`

## Details

- Two curves with consistent colors; a complex-valued expression of a real variable.

## Examples

### Basic examples

```python
fig = viz.re_im(exp(I*x), x=(0, 6))
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('parametric', 'component'), ('parametric', 'component')]
```

### Options

```python
fig = viz.re_im(exp(I*a*x), variable=x, x=(0, 6), parameters={a: viz.slider(0, 3, value=1)})
[i['name'] for i in fig.spec.to_dict()['inputs']]
```
```text
= ['x', 'a']
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `variable` |  | `None` | the variable the operation acts in |
| `parameters` |  | `None` | a mapping symbol -> `viz.slider(...)`, `viz.selector(...)` or a fixed number for the parameters of the expressions |

## Related functions

[`viz.abs_arg`](viz.abs_arg.md) · [`viz.complex_plot`](viz.complex_plot.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
