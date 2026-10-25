# part

> `part(expr, i)`  
> the i-th part of a list or expression (1-based; negative i counts from the end).
>
> `part(expr, i, j, ...)`  
> the part at successive levels, as `expr[[i, j, ...]]`.
>
> `part(expr, {i1, i2, ...})`  
> the list of the parts at those indices.
>
> `part(expr, All, j)`  
> the j-th part of every element.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Part[expr, i, j, ...]` (`expr[[i, j]]`). Indices start at 1, negative ones count from the end, a list of indices selects several parts, `All` takes every element at that level. A sum or product is addressed by its terms or factors in canonical order (`part(1 + x + x^2, 2)` is `x`); the head `f(a, b)` has parts a and b; `a -> b` has parts a and b.
- A span `i ;; j` is recognised only as a value (it does not parse inside `part(...)`). An index out of range, or 0, is an error (the message may name an inner element, e.g. `part: a has no parts`).

## Examples

### Basic examples

```ws
part({a, b, c, d}, 2)
part({a, b, c, d}, -1)
part({{1, 2}, {3, 4}}, 2, 1)
```
```text
b
d
3
```

### Scope

```ws
part({a, b, c, d}, {1, 3})
part({{1, 2}, {3, 4}}, All, 2)
part(1 + x + x^2, 2)
part(f(a, b), 1)
```
```text
{a, c}
{2, 4}
x
a
```

### Properties and relations

```ws
part({a, b, c}, 1) = first({a, b, c})
part({a, b, c}, -1) = last({a, b, c})
part({{1, 2}, {3, 4}}, All, 1) = map(first, {{1, 2}, {3, 4}})
```
```text
a = a
c = c
[1, 3] = [1, 3]
```

## Related functions

[`first`](first.md) · [`last`](last.md) · [`take`](take.md) · [`mapAt`](mapAt.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)
