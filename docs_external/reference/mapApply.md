# mapApply

> `mapApply(f, list)`  
> f applied to the elements of each sublist: {f(x1, x2, ...), ...}.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Apply[f, list, {1}]`, or `f @@@ list`. Each element of `list` must be a list; its elements become the arguments of `f`.

## Examples

### Basic examples

```ws
mapApply(f, {{1, 2}, {3, 4}})
```
```text
{f(1, 2), f(3, 4)}
```

### Scope

```ws
mapApply((a, b) |-> a b, {{1, 2}, {3, 4}})
mapApply(f, {{1}, {2, 3}, {}})
```
```text
{2, 12}
{f(1), f(2, 3), f()}
```

### Properties and relations

```ws
mapApply(f, {{1, 2}, {3, 4}}) = map(r |-> applyList(f, r), {{1, 2}, {3, 4}})
```
```text
[f(1, 2), f(3, 4)] = [f(1, 2), f(3, 4)]
```

## Related functions

[`applyList`](applyList.md) · [`map`](map.md) · [`mapThread`](mapThread.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)
