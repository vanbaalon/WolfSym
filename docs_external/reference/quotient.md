# quotient

> `quotient(a, b)`  
> the floor of a/b for integers or rationals.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Quotient[a, b]` (floor). `quotient(-7, 5)` is -2. Rationals work (`quotient(7/2, 2)` is 1); symbolic arguments stay an unevaluated call. Division by zero is an error.

## Examples

### Basic examples

```ws
quotient(17, 5)
quotient(-7, 5)
```
```text
3
-2
```

### Scope

```ws
5 quotient(17, 5) + mod(17, 5)
quotient(7/2, 2)
quotient(x, 2)
```
```text
17
1
quotient(x, 2)
```

## Related functions

[`mod`](mod.md) · [`floor`](floor.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
