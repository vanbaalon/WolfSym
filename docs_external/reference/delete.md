# delete

> `delete(list, k)`  
> list without its k-th element (negative k counts from the end).
>
> `delete(list, {{k1}, {k2}, ...})`  
> list without the elements at those positions.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Delete[list, k]` and `Delete[list, {{k1}, {k2}}]` for a flat list. Positions are 1-based; the positions are removed at once (they refer to the original list).
- A position out of range (including 0) is ignored silently. Deep positions `{i, j}` are not supported.

## Examples

### Basic examples

```ws
delete({a, b, c, d}, 2)
delete({a, b, c, d}, -1)
```
```text
{a, c, d}
{a, b, c}
```

### Scope

```ws
delete({a, b, c, d}, {{1}, {3}})
delete({a, b, c}, 5)
```
```text
{b, d}
{a, b, c}
```

### Properties and relations

```ws
delete({a, b, c, d}, 1) = rest({a, b, c, d})
delete({a, b, c, d}, -1) = most({a, b, c, d})
```
```text
[b, c, d] = [b, c, d]
[a, b, c] = [a, b, c]
```

## Related functions

[`deleteCases`](deleteCases.md) · [`drop`](drop.md) · [`take`](take.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)
