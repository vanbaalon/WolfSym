# einstein

> `einstein(g)`  
> the Einstein tensor G_ab = R_ab - R g_ab / 2 as a matrix.

*Module:* `wolfsymb.script`

## Details

- Components with unknown functions of the coordinates, such as `A(r)`, are allowed, so the field equations of an ansatz come out as differential equations for `dsolve`. In two dimensions G_ab vanishes identically.

## Examples

### Basic examples

```ws
g := metric({{r^2, 0}, {0, r^2 sin(th)^2}}, {th, ph})
einstein(g)
```
```text
{{0, 0}, {0, 0}}
```

### Scope

```ws
f := 1 - 2M/r
einstein(metric(diag(-f, 1/f, r^2, r^2 sin(th)^2), {t, r, th, ph}))
```
```text
{{0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}}
```

```ws
einstein(metric(diag(-A(r), 1/B(r), r^2, r^2 sin(th)^2), {t, r, th, ph}))[0][0]
```
```text
(A(r) - r * A(r) * diff[r](B(r)) - A(r) * B(r)) / r^2
```

## Related functions

[`ricci`](ricci.md) · [`ricciScalar`](ricciScalar.md) · [`dsolve`](dsolve.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
