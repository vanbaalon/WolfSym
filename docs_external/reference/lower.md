# lower

> `lower(g, T)`  
> T with all its indices lowered with g_ab.
>
> `lower(g, T, k1, k2, ...)`  
> only the index slots k1, k2, ... (counted from 0) are lowered.

*Module:* `wolfsymb.script`

## Details

- The inverse of `raise`: each chosen slot is contracted with g_ab. A vector is slot 0.

## Examples

### Basic examples

```ws
g := metric({{r^2, 0}, {0, r^2 sin(th)^2}}, {th, ph})
lower(g, {1, 2})
```
```text
{r^2, 2 * r^2 * sin(th)^2}
```

### Scope

```ws
g := metric({{r^2, 0}, {0, r^2 sin(th)^2}}, {th, ph})
lower(g, raise(g, {1, 2}))
lower(g, {{1, 0}, {0, 1}}, 0)
```
```text
{1, 2}
{{r^2, 0}, {0, r^2 * sin(th)^2}}
```

## Related functions

[`raise`](raise.md) · [`mixed`](mixed.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
