# hypergeom.MultiGerm

> `hypergeom.MultiGerm`  
> a certified germ: point, Y = (θ^s F) balls, value, path, winding numbers.

*Module:* `wolfsymb.hypergeom`

## Details

- Fields: `point`, `Y` (balls θ^s F over `basis`), `value` (= Y[0] = F), `path` (exact points from the series point), `winding` ({component: winding number}, the abelian sheet label), `digits`, `trust`, `trace` (the steps). Methods `same_class(other)` (equal winding vectors), and for the F1 arrangement `path_class()` and `same_sheet(other)` (hypergeom.sheets).

## Examples

### Basic examples

```python
g = multi_germ(H, (R(-1, 2), R(1, 3)), digits=20)
g.value, g.basis
```
```text
= (CBall([0.936810328820601721645480251435788984402564509873609 +/- 5.34e-51] + [+/- 5.34e-51]*I), [(0, 0), (0, 1), (1, 0), (0, 2)])
```

```python
print('\n'.join(g.trace))
```
```text
principal (radial) path from the origin
series at (-1/16, 1/24): theta-vector over [(0, 0), (0, 1), (1, 0), (0, 2)] (certified tail bound)
transport along 1 segment(s): 12 Taylor steps, <= 171 terms, 290 bits, closest approach to the singular locus 0.0625
```

### Options

```python
# the fields trust, trace and restricted are filled by multi_germ / multi_continue; a copy keeps them
g2 = MultiGerm(g.series, g.values, g.point, g.Y, g.path, g.winding, g.digits, g.basis,
               trust=g.trust, trace=list(g.trace), restricted=g.restricted)
g2.value, g2.trust
```
```text
= (CBall([0.936810328820601721645480251435788984402564509873609 +/- 5.34e-51] + [+/- 5.34e-51]*I), 'numerically_enclosed')
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `trust` | str | `'numerically_enclosed'` | the trust label (multi_germ and multi_continue set 'numerically_enclosed') |
| `trace` | list | `'<factory>'` | the log of the steps that produced the germ (series point, segments, precision) |
| `restricted` | object | `None` | for a point on a singular component through the origin: the data of the restricted system on that line (None otherwise); such a germ cannot be continued |

## Related functions

[`hypergeom.multi_germ`](hypergeom.multi_germ.md)

## Guides

[Multivariate hypergeometric functions (Appell, Lauricella, Horn)](guide-hypergeometric-multivariate.md)
