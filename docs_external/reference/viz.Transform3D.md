# viz.Transform3D

> `viz.Transform3D(matrix: 'tuple')`  
> A row-major 4 x 4 affine matrix for 3D groups; `A @ B` applies B first.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
(viz.translate3d(1, 0, 0) @ viz.scale3d(2)).matrix[:4]
```
```text
= (2.0, 0.0, 0.0, 1.0)
```

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
