# hypergeom.ContinuationPath

> `hypergeom.ContinuationPath([z0, z1, ...])`  
> an exact polygonal path (Gaussian rational waypoints).
>
> `ContinuationPath.circle(centre, through=z0, orientation='ccw')`  
> a closed polygon around centre.
>
> `ContinuationPath.loop(around, basepoint, radius=None)`  
> a lasso around a point or 'infinity'.
>
> `ContinuationPath.to(end, start=0, passing='above_1')`  
> start → s ± i·height → end: passing above (or below) the point s.

*Module:* `wolfsymb.hypergeom`

## Details

- Floats are taken at their exact binary values; complex points as Gaussian rationals.
- `word(singular_points)`: the reduced word, (index, ±1) per counterclockwise/clockwise crossing of the ray s + u·i above each singular point.
- Paths compose with `+`; `reversed()` inverts.

## Examples

### Basic examples

```python
P = ContinuationPath.to(2, start=rational(1, 2), passing='above_1')
P
```
```text
= ContinuationPath(1/2 -> 1+1/2*I -> 2)
```

```python
P.word([0, 1])
```
```text
= ((1, -1),)
```

```python
loop = ContinuationPath.circle(centre=1, through=rational(1, 2), vertices=8)
loop.word([0, 1]), (loop + loop.reversed()).word([0, 1])
```
```text
= (((1, 1),), ())
```

### Scope

```python
ContinuationPath.loop('infinity', rational(1, 2) + I/2).word([0, 1])
```
```text
= ((1, -1), (0, -1))
```

### Options

```python
ContinuationPath(0, waypoints=[1 + I, 3 + I], end=3)
```
```text
= ContinuationPath(0 -> 1+1*I -> 3+1*I -> 3)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `waypoints` |  | `'()'` | intermediate vertices when the path is given as ContinuationPath(start, waypoints=..., end=...) |
| `end` |  | `None` | the last vertex in the start/waypoints/end form |

## Related functions

[`hypergeom.hyper_continue`](hypergeom.hyper_continue.md)

## Guides

[Hypergeometric continuation, monodromy and asymptotics](guide-hypergeometric-continuation.md)
