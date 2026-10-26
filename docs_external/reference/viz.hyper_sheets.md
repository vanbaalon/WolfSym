# viz.hyper_sheets

> `viz.hyper_sheets(F, around, loops=2)`  
> the values at a base point after k = -loops..loops loops around a singular point, in the value plane.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.hyper_sheets(F, 1)
[n['text'] for n in fig.spec.to_dict()['scene'] if n['metadata'].get('kind') == 'constant_step']
```
```text
= ['\\Delta = -4\\pi i']
```

### Options

```python
viz.hyper_sheets(G, 1, basepoint=rational(1, 4), loops=1, digits=15, title='G').spec.to_dict()['data_context']['values']
```
```text
= {'-1': [3.2103924704647286, 0.5821690378903582, 3.600790039933482e-18], '0': [1.0377080424644207, 0.0, 7.030486961893741e-30], '1': [3.2103924704647286, -0.5821690378903582, 3.600790039933482e-18]}
```

### Scripts

```ws
s = hyperSheets(hypergeometric2F1(1/3, 1/2, 5/4, z), 1)
```
```text
s = Figure(wolfsymb.visual/4, 840×540, 17e6cb819c95)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `basepoint` |  | `None` |  |
| `loops` |  | `2` |  |
| `digits` |  | `20` | correct significant digits of numerical results |
| `title` |  | `None` |  |

## Related functions

[`viz.hyper_monodromy_figure`](viz.hyper_monodromy_figure.md)

## Guides

[Hypergeometric functions: fast batches, plots and visual analysis](guide-hypergeometric-visual.md)
