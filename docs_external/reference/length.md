# length

> `length(expr)`  
> the number of elements of a list, or of arguments of an expression (0 for an atom).

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Length[expr]`. For a sum, product or function call it is the number of terms, factors or arguments (`length(a + b + c)` is 3, `length(f(x, y))` is 2); for a symbol or number 0. Only the top level is counted: `length({{1, 2}, {3}})` is 2.

## Examples

### Basic examples

```ws
length({1, 2, 3})
length({})
```
```text
3
0
```

### Scope

```ws
length(a + b + c)
length(f(x, y))
length(5)
length({{1, 2}, {3}})
```
```text
3
2
0
2
```

### Properties and relations

```ws
length(range(7))
length(flatten({{1, 2}, {3, {4}}}))
```
```text
7
4
```

## Related functions

[`dimensions`](dimensions.md) · [`count`](count.md) · [`total`](total.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)
