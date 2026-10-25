# mapAt

> `mapAt(f, list, k)`  
> list with f applied to its k-th element (negative k counts from the end).
>
> `mapAt(f, list, {{k1}, {k2}, ...})`  
> list with f applied to the elements at those positions.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `MapAt[f, list, k]` and `MapAt[f, list, {{k1}, {k2}}]` for a flat list; positions are 1-based.
- Difference: a flat list of integers `{k1, k2}` is read as several positions (f is applied at each; repeated positions apply f repeatedly: `mapAt(f, {a, b}, {1, 1})` is `{f(f(a)), b}`), not as a deep position. A position out of range is an error.

## Examples

### Basic examples

```ws
mapAt(f, {a, b, c, d}, 2)
mapAt(f, {a, b, c, d}, -1)
```
```text
{a, f(b), c, d}
{a, b, c, f(d)}
```

### Scope

```ws
mapAt(f, {a, b, c, d}, {{1}, {3}})
mapAt(f, {a, b, c, d}, {1, 1})
```
```text
{f(a), b, f(c), d}
{f(f(a)), b, c, d}
```

### Properties and relations

```ws
mapAt(x |-> 0, {1, 2, 3}, 2)
mapAt(x |-> x^2, range(5), {{2}, {4}})
```
```text
{1, 0, 3}
{1, 4, 3, 16, 5}
```

## Related functions

[`map`](map.md) · [`part`](part.md) · [`delete`](delete.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)
