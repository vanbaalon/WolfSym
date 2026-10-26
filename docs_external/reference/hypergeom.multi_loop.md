# hypergeom.multi_loop

> `hypergeom.multi_loop(base, coordinate, around, radius=None, vertices=16)`  
> a lasso in one coordinate (the others fixed at base): to the circle around ``around``, once around (counterclockwise), and back.

*Module:* `wolfsymb.hypergeom`

## Details

- Returns a list of exact points: base, then a straight segment to the circle of `radius` around `around` in coordinate `coordinate`, once around, and back; the other coordinates stay fixed. Use as `path`/`loop` of multi_continue, multi_monodromy, loop_class.

## Examples

### Basic examples

```python
multi_loop((R(1, 4), R(1, 4)), 0, R(3, 4), radius=R(1, 8), vertices=4)
```
```text
= [(1/4, 1/4), (5/8, 1/4), (3/4-1/8*I, 1/4), (7/8, 1/4), (3/4+1/8*I, 1/4), (5/8, 1/4), (1/4, 1/4)]
```

### Options

```python
multi_loop((R(1, 4), R(1, 4)), 0, R(3, 4), radius=R(1, 8), vertices=4, orientation='cw')
```
```text
= [(1/4, 1/4), (5/8, 1/4), (3/4+1/8*I, 1/4), (7/8, 1/4), (3/4-1/8*I, 1/4), (5/8, 1/4), (1/4, 1/4)]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `radius` |  | `None` | the radius of the circle around `around` (default, or a radius not smaller than the distance: the circle through the base point itself) |
| `vertices` | int | `16` | number of vertices of the circle polygon (default 16) |
| `orientation` | str | `'ccw'` | 'ccw' (default, positive) or 'cw' |

## Related functions

[`hypergeom.multi_monodromy`](hypergeom.multi_monodromy.md) · [`hypergeom.multi_path`](hypergeom.multi_path.md)

## Guides

[Multivariate hypergeometric functions (Appell, Lauricella, Horn)](guide-hypergeometric-multivariate.md)
