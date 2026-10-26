# viz.with_numeric_backend

> `viz.with_numeric_backend(figure, backend='wasm')`  
> Request the optional bounded WASM arithmetic backend; unsupported programs keep the JavaScript interpreter.

*Module:* `wolfsymb.viz`

## Details

- Request the optional bounded arithmetic WASM backend; unsupported programs retain the JavaScript interpreter. Actual use is reported in diagnostics.

## Examples

### Basic examples

```python
viz.with_numeric_backend(viz.plot(sin(x), x=(0, 1)), 'javascript').spec.to_dict()['schema']
```
```text
= wolfsymb.visual/1
```

### Options

```python
fig = viz.with_numeric_backend(viz.density(x*y, x=(0, 1), y=(0, 1)), backend='javascript')
fig.spec.to_dict()['plots'][0]['program']['backend']
```
```text
= javascript
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `backend` |  | `'wasm'` | how the result is computed (see the forms above) |

## Related functions

[`viz.verify_publication`](viz.verify_publication.md) · [`viz.wolfbook_adapter`](viz.wolfbook_adapter.md) · [`viz.unpack_data`](viz.unpack_data.md) · [`viz.function_support`](viz.function_support.md) · [`viz.large_heatmap`](viz.large_heatmap.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
