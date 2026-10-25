# sqrtDet

> `sqrtDet(g)`  
> sqrt(|det g|), the volume element of the metric g, with the perfect squares taken out.

*Module:* `wolfsymb.script`

## Details

- Positive root, taken factor by factor: for the 2-sphere it is r^2 sin(th), assuming sin(th) > 0 (the usual coordinate range). No absolute values appear in the result.

## Examples

### Basic examples

```ws
g := metric({{r^2, 0}, {0, r^2 sin(th)^2}}, {th, ph})
sqrtDet(g)
```
```text
r^2 * sin(th)
```

### Scope

```ws
metric({{-1, 0, 0}, {0, 1, 0}, {0, 0, r^2}}, {t, x, ph}) // sqrtDet
```
```text
r
```

## Related functions

[`det`](det.md) · [`laplacian`](laplacian.md) · [`Metric`](Metric.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
