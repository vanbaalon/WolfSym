# toString

> `toString(e)`  
> the text of an expression or list, as printed in a script.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `ToString[e]` (the plain `InputForm`-like text, no format argument). Rational numbers print as `1/3`, lists with braces.

## Examples

### Basic examples

```ws
toString(x^2 + 1)
toString({1, 2})
```
```text
x^2 + 1
{1, 2}
```

### Scope

```ws
stringJoin("result: ", toString(1/3))
```
```text
result: 1/3
```

## Related functions

[`stringJoin`](stringJoin.md) · [`stringRiffle`](stringRiffle.md) · [`to_text`](to_text.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
