# viz.hyper_path_values

> `viz.hyper_path_values(hp)`  
> two figures: Re F, Im F, |F| along the path with the certified knots, and the continuous arg F.

*Module:* `wolfsymb.viz`

## Details

- Returns the pair (values figure, argument figure); the argument is unwrapped (continuous along the path).

## Examples

### Basic examples

```python
values, argument = viz.hyper_path_values(viz.hyper_path(F, samples=4))
argument.spec.to_dict()['plots'][0]['data'][-1]
```
```text
= [1.0, -1.4609228097313778]
```

### Options

```python
viz.hyper_path_values(viz.hyper_path(F, samples=4), title='F', width=700, height=400)
```
```text
= (Figure(wolfsymb.visual/4, 700×400, 70976c33a0c9), Figure(wolfsymb.visual/4, 700×400, 4e2749fc737b))
```

### Scripts

```ws
r = hyperPathPlot(hypergeometric2F1(1/3, 1/2, 5/4, z), {0, 1/2 + I/2, 2})
```
```text
r = [Figure(wolfsymb.visual/4, 760×420, 69189dcb9bcd), Figure(wolfsymb.visual/4, 760×420, c4467df42010)]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `title` |  | `None` | the figure title (None: generated from F) |
| `width` |  | `760` | the figure width in pixels |
| `height` |  | `420` | the figure height in pixels |

## Related functions

[`viz.hyper_path`](viz.hyper_path.md)

## Guides

[Hypergeometric functions: fast batches, plots and visual analysis](guide-hypergeometric-visual.md)
