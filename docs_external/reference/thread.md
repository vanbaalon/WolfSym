# thread

> `thread(expr)`  
> returns expr unchanged (arithmetic on lists is already elementwise).

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Thread[f[{a, b}, {c, d}]]`. In `.ws` scripts `thread` is the identity function: it does not distribute a function over list arguments. Arithmetic does that by itself: `{1, 2} + {3, 4}` is `{4, 6}` and `{a, b} c` is `{a c, b c}`. To thread a function use `mapThread(f, {l1, l2})`.

## Examples

### Basic examples

```ws
thread({1, 2} + {3, 4})
thread({a, b} c)
```
```text
{4, 6}
{a * c, b * c}
```

### Properties and relations

```ws
thread(1)
mapThread(f, {{a, b}, {c, d}})
```
```text
1
{f(a, c), f(b, d)}
```

## Related functions

[`mapThread`](mapThread.md) · [`map`](map.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)
