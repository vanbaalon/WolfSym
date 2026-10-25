# array

> `array(f, n)`  
> the list {f(1), ..., f(n)}.
>
> `array(f, {n1, n2, ...})`  
> the nested list of f(i1, i2, ...) with each index from 1 to its size.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Array[f, n]` and `Array[f, {n1, n2}]`; indices start at 1 and the origin cannot be changed.
- `f` is a name or a pure function with one argument per dimension; an unknown name stays symbolic (`array(f, 3)` is `{f(1), f(2), f(3)}`). A zero size gives the empty list.

## Examples

### Basic examples

```ws
array(i |-> i^2, 5)
array(f, 3)
```
```text
{1, 4, 9, 16, 25}
{f(1), f(2), f(3)}
```

### Scope

```ws
array((i, j) |-> i + j, {2, 3})
array(f, {2, 2})
```
```text
{{2, 3, 4}, {3, 4, 5}}
{{f(1, 1), f(1, 2)}, {f(2, 1), f(2, 2)}}
```

### Properties and relations

```ws
dimensions(array((i, j) |-> i j, {3, 4}))
```
```text
{3, 4}
```

## Related functions

[`constantArray`](constantArray.md) · [`range`](range.md) · [`dimensions`](dimensions.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)
