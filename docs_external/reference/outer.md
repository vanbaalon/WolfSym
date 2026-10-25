# outer

> `outer(f, l1, l2)`  
> the matrix {{f(a, b) for b in l2} for a in l1}.
>
> `outer(f, l1, l2, l3, ...)`  
> the flat list of f(a, b, c, ...) over all combinations, last list varying fastest.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Outer[f, l1, l2]`. Difference: with two lists the result is nested (a matrix); with three or more lists it is flat, whereas Mathematica nests one level per list. The lists are not flattened further; each is used at its top level.

## Examples

### Basic examples

```ws
outer(f, {1, 2}, {a, b, c})
outer((x, y) |-> x y, {1, 2, 3}, {1, 2, 3})
```
```text
{{f(1, a), f(1, b), f(1, c)}, {f(2, a), f(2, b), f(2, c)}}
{{1, 2, 3}, {2, 4, 6}, {3, 6, 9}}
```

### Scope

```ws
outer(f, {1, 2}, {3}, {4, 5})
```
```text
{f(1, 3, 4), f(1, 3, 5), f(2, 3, 4), f(2, 3, 5)}
```

### Properties and relations

```ws
dimensions(outer(f, range(3), range(4)))
outer((i, j) |-> i + j, {1, 2}, {10, 20}) = array((i, j) |-> i + 10 j, {2, 2})
```
```text
{3, 4}
[[11, 21], [12, 22]] = [[11, 21], [12, 22]]
```

## Related functions

[`tuples`](tuples.md) · [`mapThread`](mapThread.md) · [`array`](array.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)
