# padLeft

> `padLeft(list, n)`  
> list padded with 0 on the left (or cut, keeping the last n elements) to length n.
>
> `padLeft(list, n, x)`  
> the same, padding with x.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `PadLeft[list, n]` and `PadLeft[list, n, x]` with a scalar padding. A list longer than n is truncated keeping its last n elements.
- Cyclic padding (a list padding) and offsets are not supported: the padding is one element.

## Examples

### Basic examples

```ws
padLeft({1, 2}, 5)
padLeft({1, 2}, 5, x)
```
```text
{0, 0, 0, 1, 2}
{x, x, x, 1, 2}
```

### Scope

```ws
padLeft({1, 2, 3, 4}, 2)
padLeft({}, 3)
```
```text
{3, 4}
{0, 0, 0}
```

### Properties and relations

```ws
padLeft({1, 2, 3}, 5) = reverse(padRight(reverse({1, 2, 3}), 5))
```
```text
[0, 0, 1, 2, 3] = [0, 0, 1, 2, 3]
```

## Related functions

[`padRight`](padRight.md) · [`take`](take.md) · [`constantArray`](constantArray.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)
