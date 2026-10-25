# riffle

> `riffle(list, x)`  
> list with x inserted between consecutive elements.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Riffle[list, x]`. A list `x` is inserted as one element; Mathematica's interleaving form `Riffle[list, {x1, x2, ...}]` is not implemented (the second list is inserted whole between every pair).
- A list of fewer than two elements is returned unchanged.

## Examples

### Basic examples

```ws
riffle({a, b, c}, x)
```
```text
{a, x, b, x, c}
```

### Scope

```ws
riffle({a}, x)
riffle({}, x)
riffle({1, 2, 3}, 0)
```
```text
{a}
{}
{1, 0, 2, 0, 3}
```

### Properties and relations

```ws
length(riffle(range(5), 0))
```
```text
9
```

## Related functions

[`join`](join.md) · [`partition`](partition.md) · [`stringRiffle`](stringRiffle.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)
