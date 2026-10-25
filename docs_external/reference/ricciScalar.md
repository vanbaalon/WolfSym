# ricciScalar

> `ricciScalar(g)`  
> the scalar curvature R = g^ab R_ab.

*Module:* `wolfsymb.script`

## Details

- MTW convention: the 2-sphere of radius r has R = 2/r^2 and a flat metric has 0.

## Examples

### Basic examples

```ws
g := metric({{r^2, 0}, {0, r^2 sin(th)^2}}, {th, ph})
ricciScalar(g)
```
```text
2 / r^2
```

### Scope

```ws
ricciScalar(metric(diag(1, r^2, r^2 sin(th)^2), {r, th, ph}))
```
```text
0
```

## Related functions

[`ricci`](ricci.md) · [`einstein`](einstein.md) · [`kretschmann`](kretschmann.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
