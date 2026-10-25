# viz.with_numeric_backend

> `viz.with_numeric_backend(figure, backend='wasm')`  
> Request the optional bounded WASM arithmetic backend; unsupported programs keep the JavaScript interpreter.

*Module:* `wolfsymb.viz`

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

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
