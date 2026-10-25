# mapAt

> `mapAt(f, list, k)`  
> list with f applied to its k-th element (negative k counts from the end).
>
> `mapAt(f, list, {i, j, ...})`  
> f applied to the deep part list[[i, j, ...]].
>
> `mapAt(f, list, {{p1}, {p2}, ...})`  
> f applied at several positions, each pi an index or an index list.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `MapAt[f, list, k]`, `MapAt[f, list, {i, j}]` and `MapAt[f, list, {{i}, {j}}]`; positions are 1-based. A flat list of integers is one deep position, a list of lists several positions.
- A position out of range is an error that names the valid range (`mapAt: position 5 out of range 1 .. 4`).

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
mapAt(f, {{a, b}, {c, d}}, {2, 1})
mapAt(f, {{a, b}, {c, d}}, {{1, 2}, {2, 1}})
```
```text
{f(a), b, f(c), d}
{{a, b}, {f(c), d}}
{{a, f(b)}, {f(c), d}}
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
