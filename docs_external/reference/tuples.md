# tuples

> `tuples(list, n)`  
> all lists of n elements chosen from list with repetition, in lexicographic order.
>
> `tuples({l1, l2, ...})`  
> the Cartesian product: all lists {x1, x2, ...} with xi taken from li.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Tuples[list, n]` and `Tuples[{l1, l2, ...}]`. The result has length(list)^n elements (`tuples(list, 0)` is `{{}}`), ordered by position in the lists, the last one varying fastest.

## Examples

### Basic examples

```ws
tuples({0, 1}, 3)
tuples({a, b}, 2)
```
```text
{{0, 0, 0}, {0, 0, 1}, {0, 1, 0}, {0, 1, 1}, {1, 0, 0}, {1, 0, 1}, {1, 1, 0}, {1, 1, 1}}
{{a, a}, {a, b}, {b, a}, {b, b}}
```

### Scope

```ws
tuples({{a, b}, {1, 2, 3}})
tuples({a, b}, 0)
```
```text
{{a, 1}, {a, 2}, {a, 3}, {b, 1}, {b, 2}, {b, 3}}
{{}}
```

### Properties and relations

```ws
length(tuples(range(3), 4))
total(map(t |-> total(t), tuples({0, 1}, 3)))
```
```text
81
12
```

## Related functions

[`permutations`](permutations.md) · [`subsets`](subsets.md) · [`outer`](outer.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)
