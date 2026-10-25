# map

> `map(f, list)`  
> the list {f(e1), f(e2), ...}.
>
> `map(f, a + b + ...)`  
> f applied to each term of a sum or factor of a product, rebuilt with the same head.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Map[f, list]` (level 1) and `Map[f, a + b]`. `f` is a name or a pure function. For a sum or product the head is kept (`map(f, a + b)` is `f(a) + f(b)`); an atom is returned unchanged (`map(f, x)` is `x`).
- Only level 1 is mapped: the function receives each sublist whole, `map(total, {{1, 2}, {3}})` is `{3, 3}`.

## Examples

### Basic examples

```ws
map(f, {1, 2, 3})
map(x |-> x^2, {1, 2, 3})
```
```text
{f(1), f(2), f(3)}
{1, 4, 9}
```

### Scope

```ws
map(f, a + b)
map(f, x)
map(total, {{1, 2}, {3}})
map(x |-> x > 2, {1, 2, 3})
```
```text
f(a) + f(b)
x
{3, 3}
{false, false, true}
```

### Properties and relations

```ws
total(map(k |-> 1/k, range(4)))
map(f, join({1}, {2})) = join(map(f, {1}), map(f, {2}))
```
```text
25/12
[f(1), f(2)] = [f(1), f(2)]
```

## Related functions

[`mapApply`](mapApply.md) · [`mapAt`](mapAt.md) · [`mapThread`](mapThread.md) · [`apply`](apply.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)
