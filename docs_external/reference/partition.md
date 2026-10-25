# partition

> `partition(list, n)`  
> the consecutive non-overlapping sublists of length n (an incomplete tail is dropped).
>
> `partition(list, n, d)`  
> the sublists of length n starting every d elements.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Partition[list, n]` and `Partition[list, n, d]`. A tail shorter than n is dropped (`partition({1, 2}, 3)` is `{}`). `d = 1` gives all the overlapping windows.

## Examples

### Basic examples

```ws
partition({1, 2, 3, 4, 5, 6, 7}, 3)
partition({1, 2, 3, 4, 5}, 2, 1)
```
```text
{{1, 2, 3}, {4, 5, 6}}
{{1, 2}, {2, 3}, {3, 4}, {4, 5}}
```

### Scope

```ws
partition({1, 2, 3, 4, 5, 6}, 4, 2)
partition({1, 2}, 3)
```
```text
{{1, 2, 3, 4}, {3, 4, 5, 6}}
{}
```

### Properties and relations

```ws
L := {1, 4, 9, 16}
map(w |-> (last(w) - first(w)), partition(L, 2, 1))
differences(L)
```
```text
{3, 5, 7}
{3, 5, 7}
```

```ws
flatten(partition(range(6), 2)) = range(6)
```
```text
[1, 2, 3, 4, 5, 6] = [1, 2, 3, 4, 5, 6]
```

## Related functions

[`flatten`](flatten.md) · [`differences`](differences.md) · [`take`](take.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)
