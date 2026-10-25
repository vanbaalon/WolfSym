# geodesics

> `geodesics(g, {x1(s), x2(s), ...})`  
> the geodesic equations as a list of expressions, each equal to zero.

*Module:* `wolfsymb.script`

## Details

- For each coordinate, x''^a + Gamma^a_bc x'^b x'^c, with the curve given as functions of an affine parameter, in the order of the coordinates of the metric. Entries are expressions that vanish on a geodesic; use `zeroForm`-style equations or `dsolve` on them.

## Examples

### Basic examples

```ws
g := metric({{r^2, 0}, {0, r^2 sin(th)^2}}, {th, ph})
geodesics(g, {th(s), ph(s)})
```
```text
{diff[s, s](th(s)) - cos(th(s)) * diff[s](ph(s))^2 * sin(th(s)), 2 * cos(th(s)) * diff[s](ph(s)) * diff[s](th(s)) / sin(th(s)) + diff[s, s](ph(s))}
```

### Scope

```ws
geodesics(metric(diag(1, r^2), {r, ph}), {r(s), ph(s)})
```
```text
{diff[s, s](r(s)) - diff[s](ph(s))^2 * r(s), 2 * diff[s](ph(s)) * diff[s](r(s)) / r(s) + diff[s, s](ph(s))}
```

## Related functions

[`christoffel`](christoffel.md) · [`dsolve`](dsolve.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
