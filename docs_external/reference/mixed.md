# mixed

> `mixed(g, T)`  
> T^a_b from T_ab: the first index raised.

*Module:* `wolfsymb.script`

## Details

- `raise(g, T, 0)`. The result is a matrix with first index up and second down; for T = g it is the identity matrix.

## Examples

### Basic examples

```ws
g := metric({{r^2, 0}, {0, r^2 sin(th)^2}}, {th, ph})
mixed(g, {{1, 0}, {0, 1}})
```
```text
{{1 / r^2, 0}, {0, 1 / (r^2 * sin(th)^2)}}
```

### Scope

```ws
g := metric({{r^2, 0}, {0, r^2 sin(th)^2}}, {th, ph})
mixed(g, components(g))
```
```text
{{1, 0}, {0, 1}}
```

## Related functions

[`raise`](raise.md) · [`lower`](lower.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
