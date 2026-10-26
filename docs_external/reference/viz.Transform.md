# viz.Transform

> `viz.Transform(matrix: 'tuple' = (1, 0, 0, 1, 0, 0))`  
> An SVG-style affine matrix (a, b, c, d, e, f); `A @ B` applies B first.

*Module:* `wolfsymb.viz`

## Details

- SVG-style affine matrix (a,b,c,d,e,f); A @ B applies B first.

## Examples

### Basic examples

```python
(viz.translate(1, 2) @ viz.scale(2)).matrix
```
```text
= (2, 0, 0, 2, 1, 2)
```

### Options

```python
viz.Transform(matrix=(1, 0, 0, 1, 5, -2))
```
```text
= Transform(matrix=(1, 0, 0, 1, 5, -2))
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `matrix` | tuple | `'(1, 0, 0, 1, 0, 0)'` | the six affine coefficients (a, b, c, d, e, f), as in SVG: x' = a x + c y + e, y' = b x + d y + f |

## Related functions

[`viz.style`](viz.style.md) · [`viz.translate`](viz.translate.md) · [`viz.Style`](viz.Style-class.md) · [`viz.rotate`](viz.rotate.md) · [`viz.Primitive`](viz.Primitive.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
