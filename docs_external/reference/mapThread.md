# mapThread

> `mapThread(f, {l1, l2, ...})`  
> the list {f(l1[1], l2[1], ...), f(l1[2], l2[2], ...), ...}.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `MapThread[f, {l1, l2, ...}]`. `f` takes one argument per list. Difference: lists of unequal length are not an error; the result stops at the shortest list (`mapThread(f, {{a, b, c}, {1, 2}})` is `{f(a, 1), f(b, 2)}`).

## Examples

### Basic examples

```ws
mapThread(f, {{a, b}, {c, d}})
mapThread((x, y) |-> x + y, {{1, 2, 3}, {10, 20, 30}})
```
```text
{f(a, c), f(b, d)}
{11, 22, 33}
```

### Scope

```ws
mapThread((a, b, c) |-> a + b + c, {{1, 2}, {3, 4}, {5, 6}})
mapThread(f, {{a, b, c}, {1, 2}})
```
```text
{9, 12}
{f(a, 1), f(b, 2)}
```

### Properties and relations

```ws
mapThread((x, y) |-> x y, {{1, 2, 3}, {4, 5, 6}})
{1, 2, 3} * {4, 5, 6}
```
```text
{4, 10, 18}
{4, 10, 18}
```

```ws
total(mapThread((x, y) |-> x y, {{1, 2, 3}, {4, 5, 6}}))
```
```text
32
```

## Related functions

[`map`](map.md) · [`mapApply`](mapApply.md) · [`outer`](outer.md) · [`thread`](thread.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)
