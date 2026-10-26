# hypergeom.multi_loop

> `hypergeom.multi_loop(base, coordinate, around, radius=None, vertices=16)`  
> a lasso in one coordinate (the others fixed at base): to the circle around ``around``, once around (counterclockwise), and back.

*Module:* `wolfsymb.hypergeom`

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
| `radius` |  | `None` | A lasso in one coordinate: the other coordinates stay at ``base``; coordinate ``coordinate`` goes from its base value to the circle around ``around`` (of ``radius``), once around, and back (ContinuationPath.loop). |
| `vertices` | int | `16` |  |
| `orientation` | str | `'ccw'` |  |

## Related functions

[`hypergeom.multi_monodromy`](hypergeom.multi_monodromy.md) · [`hypergeom.multi_path`](hypergeom.multi_path.md)

## Guides

[Multivariate hypergeometric functions (Appell, Lauricella, Horn)](guide-hypergeometric-multivariate.md)
