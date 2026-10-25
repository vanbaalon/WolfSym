# components

> `components(g)`  
> the matrix of components g_ab of a metric (a list of rows).

*Module:* `wolfsymb.script`

## Details

- g is a value made by `metric(components, coordinates)`. The result is the list of rows supplied (or computed by `changeCoordinates`).

## Examples

### Basic examples

```ws
g := metric({{r^2, 0}, {0, r^2 sin(th)^2}}, {th, ph})
components(g)
```
```text
{{r^2, 0}, {0, r^2 * sin(th)^2}}
```

### Scope

```ws
w := metric({{1, 0}, {0, 1}}, {x, y})
c := changeCoordinates(w, {x -> r cos(t), y -> r sin(t)}, {r, t})
components(c)
```
```text
{{1, 0}, {0, r^2}}
```

## Related functions

[`Metric`](Metric.md) · [`inverse`](inverse.md) · [`changeCoordinates`](changeCoordinates.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
