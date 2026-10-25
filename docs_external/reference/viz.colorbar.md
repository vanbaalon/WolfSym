# viz.colorbar

> `viz.colorbar(minimum, maximum, label="", colors=(...), panels=())`  
> a continuous color mapping declaration.

*Module:* `wolfsymb.viz`

## Details

- Passed as `colorbars=[...]` to `viz.grid`; `panels=['panel:0']` scopes it. It describes the caller's mapping and does not infer values from line colors. At most four per document.

## Examples

### Basic examples

```python
viz.colorbar(-1, 1, label='u', colors=('#3067c9', '#f7f9fc', '#b94d31'))
```
```text
= ColorBar(_json='{"colors":["#3067c9","#f7f9fc","#b94d31"],"domain":[-1,1],"label":"u","panels":[]}')
```

### Options

```python
viz.colorbar(0, 10, label='v', colors=('#ff0000', '#0000ff'), panels=['panel:0', 'panel:1'])
```
```text
= ColorBar(_json='{"colors":["#ff0000","#0000ff"],"domain":[0,10],"label":"v","panels":["panel:0","panel:1"]}')
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `label` |  | `''` |  |
| `colors` |  | `"('#3067c9', '#f7f9fc', '#b94d31')"` |  |
| `panels` |  | `'()'` |  |

## Related functions

[`viz.grid`](viz.grid.md) · [`viz.density`](viz.density.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
