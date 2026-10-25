# union

> `union(l1, l2, ...)`  
> the sorted list of the distinct elements occurring in any of the lists.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Union[l1, l2, ...]`. The result is sorted with the order of `sort` and has no repeated elements; with one list it sorts and deduplicates.

## Examples

### Basic examples

```ws
union({3, 1, 2}, {2, 5})
union({b, a, b})
```
```text
{1, 2, 3, 5}
{a, b}
```

### Properties and relations

```ws
union({1, 2}, {2, 3}) = sort(deleteDuplicates(join({1, 2}, {2, 3})))
union({})
```
```text
[1, 2, 3] = [1, 2, 3]
{}
```

## Related functions

[`intersection`](intersection.md) · [`complement`](complement.md) · [`deleteDuplicates`](deleteDuplicates.md) · [`sort`](sort.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)
