# changeCoordinates

> `changeCoordinates(g, {x -> X(y...), ...}, {y1, y2, ...})`  
> the metric g in new coordinates y, given the old coordinates as functions of the new.
>
> `changeCoordinates(e, {x -> X(y...), ...})`  
> an expression or list e with the substitution made and simplified.

*Module:* `wolfsymb.script`

## Details

- For a metric, g'_mn = (dx^a/dy^m)(dx^b/dy^n) g_ab(x(y)), simplified; every old coordinate needs a rule and the new coordinates must be listed. For an expression, no new coordinates are given.
- Needs explicit rules old -> new; inverse relations are not solved for.

## Examples

### Basic examples

```ws
w := metric({{1, 0}, {0, 1}}, {x, y})
c := changeCoordinates(w, {x -> r cos(t), y -> r sin(t)}, {r, t})
components(c)
```
```text
{{1, 0}, {0, r^2}}
```

### Scope

```ws
changeCoordinates(x^2 + y^2, {x -> r cos(t), y -> r sin(t)})
w := metric({{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, {x, y, z})
components(changeCoordinates(w, {x -> r sin(th) cos(ph), y -> r sin(th) sin(ph), z -> r cos(th)}, {r, th, ph}))
```
```text
r^2
{{1, 0, 0}, {0, r^2, 0}, {0, 0, r^2 * sin(th)^2}}
```

## Related functions

[`components`](components.md) · [`ricciScalar`](ricciScalar.md) · [`Metric`](Metric.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
