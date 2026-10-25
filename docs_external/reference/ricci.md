# ricci

> `ricci(g)`  
> the Ricci tensor R_bd = R^a_bad as a matrix.

*Module:* `wolfsymb.script`

## Details

- Contraction of the first and third indices of `riemann(g)`: R_bd = R^a_bad (MTW sign). For a unit 2-sphere R_ab = g_ab; Ricci-flat solutions give the zero matrix.

## Examples

### Basic examples

```ws
g := metric({{r^2, 0}, {0, r^2 sin(th)^2}}, {th, ph})
ricci(g)
```
```text
{{1, 0}, {0, sin(th)^2}}
```

### Scope

```ws
f := 1 - 2M/r
ricci(metric(diag(-f, 1/f, r^2, r^2 sin(th)^2), {t, r, th, ph}))
```
```text
{{0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}}
```

## Related functions

[`ricciScalar`](ricciScalar.md) · [`einstein`](einstein.md) · [`riemann`](riemann.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
