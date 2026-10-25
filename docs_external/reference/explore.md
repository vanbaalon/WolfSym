# explore

> `explore(f, x=(a, b), parameters={p: viz.slider(lo, hi, value)})`  
> plot with bounded controls evaluated in the browser.
>
> `explore(f, variable=x, domain=(a, b), parameters=..., **options)`  
> an explicit variable.

*Module:* `wolfsymb`

## Details

- `explore` is `plot` with required `parameters`; every option of `plot` applies. The saved page keeps working with no Python or kernel: slider drag uses a preview budget and refines adaptively.
- Parameters are keyed by native symbols; a value may be a `viz.slider`, a `viz.selector` or a fixed number (no control).
- Mathematica: `Manipulate[Plot[...], {a, lo, hi}]`; the controlled content is a native expression (no arbitrary code), so it covers the `Manipulate` of a plot, not general dynamic content.

## Examples

### Basic examples

```python
fig = viz.explore(sin(a*x), x=(-6, 6), parameters={a: viz.slider(0.2, 5, value=1.5)})
[i['name'] for i in fig.spec.to_dict()['inputs']]
```
```text
= ['x', 'a']
```

### Scope

```python
fig = viz.explore(sin(a*x)/(1 + b*x*x), x=(-8, 8), parameters={a: viz.slider(.2, 5, value=1.5), b: viz.slider(0, 2, value=.25)}, title=r'f(x;a,b)')
[i['name'] for i in fig.spec.to_dict()['inputs']]
```
```text
= ['x', 'a', 'b']
```

### Possible issues

```python
# raises: parameters are required (use plot for a fixed curve).
viz.explore(sin(x), x=(0, 1))
```
```text
! TypeError: explore() missing 1 required keyword-only argument: 'parameters'
```

## Related functions

[`plot`](plot.md) · [`slider`](slider.md) · [`viz.selector`](viz.selector.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
