# integerPartitions

> `integerPartitions(n)`  
> all partitions of n into positive parts, each in decreasing order.
>
> `integerPartitions(n, k)`  
> the partitions with at most k parts.
>
> `integerPartitions(n, {k})`  
> the partitions with exactly k parts.
>
> `integerPartitions(n, {j, k})`  
> the partitions with j to k parts.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `IntegerPartitions[n]`, `[n, k]`, `[n, {k}]`, `[n, {j, k}]`. The partitions are in Mathematica's order (largest first part first, i.e. reverse lexicographic). `integerPartitions(0)` is the empty list here (Mathematica gives `{{}}`). The part-size restrictions of Mathematica (third argument) are not supported.

## Examples

### Basic examples

```ws
integerPartitions(5)
integerPartitions(5, 2)
```
```text
{{5}, {4, 1}, {3, 2}, {3, 1, 1}, {2, 2, 1}, {2, 1, 1, 1}, {1, 1, 1, 1, 1}}
{{5}, {4, 1}, {3, 2}}
```

### Scope

```ws
integerPartitions(6, {3})
integerPartitions(4, {1, 2})
integerPartitions(3, 5)
```
```text
{{4, 1, 1}, {3, 2, 1}, {2, 2, 2}}
{{4}, {3, 1}, {2, 2}}
{{3}, {2, 1}, {1, 1, 1}}
```

### Properties and relations

```ws
map(total, integerPartitions(5))
length(integerPartitions(10))
```
```text
{5, 5, 5, 5, 5, 5, 5}
42
```

## Related functions

[`subsets`](subsets.md) · [`permutations`](permutations.md) · [`tuples`](tuples.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)
