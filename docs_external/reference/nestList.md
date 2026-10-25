# nestList

> `nestList(f, x, n)`  
> the list {x, f(x), f(f(x)), ..., f^n(x)} of n + 1 iterates.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `NestList[f, x, n]`. The list has n + 1 elements, starting with x itself.

## Examples

### Basic examples

```ws
nestList(f, x, 3)
nestList(x |-> x^2, 2, 4)
```
```text
{x, f(x), f(f(x)), f(f(f(x)))}
{2, 4, 16, 256, 65536}
```

### Properties and relations

```ws
length(nestList(f, x, 5))
nestList(x |-> x + 1, 0, 4) = range(0, 4)
```
```text
6
[0, 1, 2, 3, 4] = [0, 1, 2, 3, 4]
```

## Related functions

[`nest`](nest.md) · [`fold`](fold.md) · [`accumulate`](accumulate.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)
