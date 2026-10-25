# kretschmann

> `kretschmann(g)`  
> the Kretschmann scalar R_abcd R^abcd.

*Module:* `wolfsymb.script`

## Details

- Quadratic curvature invariant. A 2-sphere of radius r gives 4/r^4; Schwarzschild gives 48 M^2/r^6.

## Examples

### Basic examples

```ws
g := metric({{r^2, 0}, {0, r^2 sin(th)^2}}, {th, ph})
kretschmann(g)
```
```text
4 / r^4
```

### Scope

```ws
f := 1 - 2M/r
kretschmann(metric(diag(-f, 1/f, r^2, r^2 sin(th)^2), {t, r, th, ph}))
```
```text
48 * M^2 / r^6
```

## Related functions

[`riemann`](riemann.md) · [`ricciScalar`](ricciScalar.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
