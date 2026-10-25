# viz.scale3d

> `viz.scale3d(x, y=None, z=None)`  
> A `Transform3D` scaling by x (and y, z; default all equal).

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
viz.scale3d(2).matrix[:4]
```
```text
= (2.0, 0, 0, 0)
```

### Options

```python
viz.scale3d(2, y=3, z=4)
```
```text
= Transform3D(matrix=(2.0, 0, 0, 0, 0, 3.0, 0, 0, 0, 0, 4.0, 0, 0, 0, 0, 1))
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `y` |  | `None` |  |
| `z` |  | `None` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
