# subsets

> `subsets(list)`  
> all sublists (in position order), from the empty one to the whole list.
>
> `subsets(list, n)`  
> all sublists of at most n elements.
>
> `subsets(list, {n})`  
> all sublists of exactly n elements.
>
> `subsets(list, {m, n})`  
> all sublists with m to n elements.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Subsets[list]`, `Subsets[list, n]`, `Subsets[list, {n}]`, `Subsets[list, {m, n}]`. Order: by size, then lexicographic by position. Subsets are of positions, so repeated elements give repeated subsets. `n` larger than the list is allowed. A list of k elements has 2^k subsets.

## Examples

### Basic examples

```ws
subsets({a, b, c})
subsets({a, b, c}, 2)
```
```text
{{}, {a}, {b}, {c}, {a, b}, {a, c}, {b, c}, {a, b, c}}
{{}, {a}, {b}, {c}, {a, b}, {a, c}, {b, c}}
```

### Scope

```ws
subsets({a, b, c, d}, {2})
subsets({a, b, c, d}, {2, 3})
subsets({})
subsets({a, b}, 5)
```
```text
{{a, b}, {a, c}, {a, d}, {b, c}, {b, d}, {c, d}}
{{a, b}, {a, c}, {a, d}, {b, c}, {b, d}, {c, d}, {a, b, c}, {a, b, d}, {a, c, d}, {b, c, d}}
{{}}
{{}, {a}, {b}, {a, b}}
```

### Properties and relations

```ws
length(subsets(range(5)))
length(subsets(range(6), {3}))
```
```text
32
20
```

## Related functions

[`permutations`](permutations.md) · [`tuples`](tuples.md) · [`integerPartitions`](integerPartitions.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)
