# viz.gpl_continuation

> `viz.gpl_continuation(letters, *, base=(0.25+0.1j), digits=30)`  
> Seed G(a1, ..., an; z) and every suffix with the core ball evaluator for continuation along a path.

*Module:* `wolfsymb.viz`

## Examples

### Options

```python
c = viz.gpl_continuation([0, 1], base=0.5 + 0.1j, digits=20).to_dict()
(c['base'], c['seed']['digits'], c['label'])
```
```text
= ([0.5, 0.1], 20, '-H_{0, 1}\\left(z\\right)')
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `base` |  | `'(0.25+0.1j)'` |  |
| `digits` |  | `30` | correct significant digits of numerical results |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
