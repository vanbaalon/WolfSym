# deleteDuplicates

> `deleteDuplicates(list)`  
> list with repeated elements removed, keeping the first occurrence of each.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `DeleteDuplicates[list]`. Elements are compared by equality (`1/2` and `2/4` are the same), the original order is kept (unlike `union`, which sorts).

## Examples

### Basic examples

```ws
deleteDuplicates({3, 1, 3, 2, 1})
```
```text
{3, 1, 2}
```

### Scope

```ws
deleteDuplicates({{1, 2}, {1, 2}, {2}})
deleteDuplicates({1/2, 2/4, 1/3})
deleteDuplicates({})
```
```text
{{1, 2}, {2}}
{1/2, 1/3}
{}
```

### Properties and relations

```ws
sort(deleteDuplicates({3, 1, 3, 2, 1})) = union({3, 1, 3, 2, 1})
```
```text
[1, 2, 3] = [1, 2, 3]
```

## Related functions

[`union`](union.md) · [`sort`](sort.md) · [`count`](count.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)
