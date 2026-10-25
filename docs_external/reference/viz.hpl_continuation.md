# viz.hpl_continuation

> `viz.hpl_continuation(word, *, base=(0.25+0.1j), digits=30)`  
> The same for HPL a-notation letters (-1, 0, 1), using H(w) = (-1)^count(1) G(w).

*Module:* `wolfsymb.viz`

## Examples

### Options

```python
c = viz.hpl_continuation([0, 1], base=0.5 + 0.1j, digits=20).to_dict()
(c['base'], c['seed']['digits'], c['label'])
```
```text
= ([0.5, 0.1], 20, 'H_{0, 1}\\left(z\\right)')
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `base` |  | `'(0.25+0.1j)'` |  |
| `digits` |  | `30` | correct significant digits of numerical results |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
