# thread

> `thread(f(l1, l2, ...))`  
> f threaded over its list arguments: {f(l1[1], l2[1], ...), ...}; non-list arguments repeat.
>
> `thread(lhs = rhs)`  
> an equation or rule of two lists as the list of elementwise equations or rules.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Thread[f[{a, b}, {c, d}]]`. The list arguments must have the same length; an argument that is not a list is repeated: `thread(f({a, b}, c))` is `{f(a, c), f(b, c)}`. Equations and rules of lists thread too, which turns `{x, y} = {1, 2}` into the system `{x = 1, y = 2}`. Plain arithmetic on lists is already elementwise (`{1, 2} + {3, 4}` is `{4, 6}`), so `thread` is needed only for other heads.
- `mapThread(f, {l1, l2})` is the same with the lists collected in one list.

## Examples

### Basic examples

```ws
thread(f({a, b}, {c, d}))
thread(f({a, b}, c))
```
```text
{f(a, c), f(b, d)}
{f(a, c), f(b, c)}
```

### Scope

```ws
thread({a, b} = {c, d})
thread({x, y} -> {1, 2})
```
```text
{a = c, b = d}
{x -> 1, y -> 2}
```

### Properties and relations

```ws
thread(f({a, b}, {c, d})) = mapThread(f, {{a, b}, {c, d}})
```
```text
[f(a, c), f(b, d)] = [f(a, c), f(b, d)]
```

## Related functions

[`mapThread`](mapThread.md) · [`map`](map.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)
