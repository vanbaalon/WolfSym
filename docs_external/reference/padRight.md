# padRight

> `padRight(list, n)`  
> list padded with 0 on the right (or cut, keeping the first n elements) to length n.
>
> `padRight(list, n, x)`  
> the same, padding with x.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `PadRight[list, n]` and `PadRight[list, n, x]` with a scalar padding. A list longer than n is truncated keeping its first n elements.
- Cyclic padding (a list padding) and offsets are not supported.

## Examples

### Basic examples

```ws
padRight({1, 2}, 5)
padRight({1, 2}, 5, x)
```
```text
{1, 2, 0, 0, 0}
{1, 2, x, x, x}
```

### Scope

```ws
padRight({1, 2, 3, 4}, 2)
padRight({}, 3)
```
```text
{1, 2}
{0, 0, 0}
```

### Properties and relations

```ws
length(padRight({a}, 7))
padRight({1, 2}, 4) = join({1, 2}, {0, 0})
```
```text
7
[1, 2, 0, 0] = [1, 2, 0, 0]
```

## Related functions

[`padLeft`](padLeft.md) · [`take`](take.md) · [`constantArray`](constantArray.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)
