# permutations

> `permutations(list)`  
> all distinct orderings of list, in lexicographic order of positions.
>
> `permutations(list, n)`  
> all distinct arrangements of n elements.
>
> `permutations(list, {n})`  
> the same.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Permutations[list]` and `Permutations[list, n]` / `{n}`. Orderings that coincide as lists are listed once (`permutations({1, 1, 2})` has 3 elements). `permutations({})` is `{{}}`. Unlike Mathematica, `permutations(list, n)` gives exactly n elements, not up to n.

## Examples

### Basic examples

```ws
permutations({a, b, c})
permutations({a, b, c}, 2)
```
```text
{{a, b, c}, {a, c, b}, {b, a, c}, {b, c, a}, {c, a, b}, {c, b, a}}
{{a, b}, {a, c}, {b, a}, {b, c}, {c, a}, {c, b}}
```

### Scope

```ws
permutations({1, 1, 2})
permutations({a, a}, 1)
permutations({})
```
```text
{{1, 1, 2}, {1, 2, 1}, {2, 1, 1}}
{{a}}
{{}}
```

### Properties and relations

```ws
length(permutations(range(5)))
length(permutations(range(5), 2))
```
```text
120
20
```

## Related functions

[`subsets`](subsets.md) · [`tuples`](tuples.md) · [`integerPartitions`](integerPartitions.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)
