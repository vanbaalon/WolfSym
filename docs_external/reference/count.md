# count

> `count(list, x)`  
> the number of elements of list equal to x.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Count[list, pattern]`. Difference: the second argument is a value compared by equality, not a pattern; to count matches use `length(cases(list, pattern))`.

## Examples

### Basic examples

```ws
count({1, 2, 1, 3, 1}, 1)
count({1, 2, 1}, 5)
```
```text
3
0
```

### Scope

```ws
count({{1}, {1}, {2}}, {1})
count({1/2, 2/4, 3/4}, 1/2)
```
```text
2
2
```

### Properties and relations

```ws
count({a, b, a}, a) = length(position({a, b, a}, a))
length(cases({1, a, 2, 3}, cond(?n, headQ(n, "Integer"))))
```
```text
2 = 2
3
```

## Related functions

[`position`](position.md) · [`memberQ`](memberQ.md) · [`cases`](cases.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)
