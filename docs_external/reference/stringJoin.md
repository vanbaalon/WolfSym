# stringJoin

> `stringJoin(a, b, ...)`  
> the concatenation of its arguments written as text.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `StringJoin[a, b, ...]`, but any argument (numbers, expressions) is converted to text first, so `stringJoin("x=", x^2)` works. A list argument is not flattened.

## Examples

### Basic examples

```ws
stringJoin("a", "b", 3)
stringJoin("x = ", x^2)
```
```text
ab3
x = x^2
```

### Scope

```ws
stringJoin("n = ", factorial(5))
```
```text
n = 120
```

## Related functions

[`stringRiffle`](stringRiffle.md) · [`toString`](toString.md) · [`stringReplace`](stringReplace.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
