# extract

> `extract(l, {i, j})`  
> the part l[[i, j]].
>
> `extract(l, {{i, j}, ...})`  
> the list of several parts.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Extract[expr, pos]` for lists.

## Examples

### Basic examples

```ws
extract({{p, q}, {r, s}}, {{1, 2}, {2, 1}})
extract({{p, q}, {r, s}}, {2, 2})
```
```text
{q, r}
s
```

## Related functions

[`part`](part.md) · [`partAt`](partAt.md)

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)
