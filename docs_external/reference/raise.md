# raise

> `raise(g, T)`  
> T with all its indices raised with g^ab.
>
> `raise(g, T, k1, k2, ...)`  
> only the index slots k1, k2, ... (counted from 0) are raised.

*Module:* `wolfsymb.script`

## Details

- T is a vector (one slot) or a nested list of components; raising multiplies each chosen slot by g^ab (the inverse of `components(g)`). With no slots given, every slot is raised.

## Examples

### Basic examples

```ws
g := metric({{r^2, 0}, {0, r^2 sin(th)^2}}, {th, ph})
raise(g, {1, 1}, 0)
raise(g, {{1, 0}, {0, 1}})
```
```text
{1 / r^2, 1 / (r^2 * sin(th)^2)}
{{1 / r^4, 0}, {0, 1 / (r^4 * sin(th)^4)}}
```

### Scope

```ws
g := metric({{r^2, 0}, {0, r^2 sin(th)^2}}, {th, ph})
raise(g, {{1, 0}, {0, 1}}, 0)
```
```text
{{1 / r^2, 0}, {0, 1 / (r^2 * sin(th)^2)}}
```

## Related functions

[`lower`](lower.md) · [`mixed`](mixed.md) · [`inverse`](inverse.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
