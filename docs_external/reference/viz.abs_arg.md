# viz.abs_arg

> `viz.abs_arg(f, x=(lo, hi))`  
> |f(x)| and arg f(x) in two linked panels.

*Module:* `wolfsymb.viz`

## Details

- The result is a two-panel document (`wolfsymb.visual/3`).

## Examples

### Basic examples

```python
fig = viz.abs_arg(exp(I*x), x=(0, 6))
d = fig.spec.to_dict()
(d['schema'], len(d['panels']))
```
```text
= ('wolfsymb.visual/3', 2)
```

### Options

```python
fig = viz.abs_arg(exp(I*a*x), variable=x, x=(0, 6), parameters={a: viz.slider(0, 3, value=1)})
[b['name'] for b in fig.spec.to_dict()['bindings']]
```
```text
= ['a']
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `variable` |  | `None` | the variable the operation acts in |
| `parameters` |  | `None` | a mapping symbol -> `viz.slider(...)`, `viz.selector(...)` or a fixed number for the parameters of the expressions |

## Related functions

[`viz.re_im`](viz.re_im.md) · [`viz.complex_plot`](viz.complex_plot.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
