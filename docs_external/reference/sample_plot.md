# sample_plot

> `sample_plot(f, (x, a, b), samples=257, backend="arb", digits=30, component="re")`  
> sample f with the core evaluator into an offline plot.
>
> `sample_plot(f, (x, a, b), time_limit=s, cancel=callable)`  
> bounded in time, cancellable.

*Module:* `wolfsymb`

## Details

- Uses `evaluate_batch`: each point keeps its status, radius, decimal midpoint, certification flag and failure message; unsupported or nonfinite samples remain gaps; the native expression, variable, context and hashes accompany the records.
- `backend="arb"` records certified point balls; `"compiled"` uses the native C code generator and records float64 estimates (`certified=False`); it does not replace Arb silently. `cancel` is a local callable checked between bounded chunks and is never saved.
- Fixed point samples make no claim between points or beyond the interval.

## Examples

### Basic examples

```python
fig = sample_plot(besselJ(0, x), (x, 0, 10), samples=9)
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('series', 'line')]
```

### Scope

```python
fig = sample_plot(gamma(x), (x, 1, 4), samples=7, digits=20)
fig.spec.to_dict()['provenance']['trust']
```
```text
= sampled-or-supplied-data
```

### Options

```python
fig = sample_plot(sin(x), (x, 0, 6), samples=5, backend='compiled', component='im')
d = fig.spec.to_dict()
s = d['data_context']['numeric_service']
(s['backend'], s['component'])
```
```text
= ('compiled', 'im')
```

```python
fig = sample_plot(sin(x), (x, 0, 6), samples=9, time_limit=60, cancel=lambda: False)
len(fig.spec.to_dict()['plots'][0]['data'])
```
```text
= 9
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `samples` |  | `257` | number of sample points, an integer from 2 to 2048 |
| `backend` |  | `'arb'` | how the result is computed (see the forms above) |
| `digits` |  | `30` | correct significant digits of numerical results |
| `component` |  | `'re'` | the part of the sampled value that is plotted: "re", "im" or "abs" |
| `time_limit` |  | `None` | seconds before the evaluation stops with `TimeBudgetExceeded` (None: no limit) |
| `cancel` |  | `None` | a callable checked between bounded chunks; when it returns True the computation stops and the figure keeps the finished part (it is never saved) |

## Related functions

[`samplePlot`](samplePlot.md) · [`enclosure_plot`](enclosure_plot.md) · [`plot`](plot.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
