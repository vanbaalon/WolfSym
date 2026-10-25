# count

> `count(list, x)`  
> the number of elements of list equal to x.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Count[list, pattern]`. The second argument is a pattern (see `cases`) or a value compared by equality; only the elements of level 1 are counted.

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
count({1, a, 2, f(x)}, cond(?n, integerQ(n)))
count({1, a, 2, f(x)}, f(?_))
```
```text
2
2
2
1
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
