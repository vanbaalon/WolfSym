# quotient

> `quotient(a, b)`  
> the floor of a/b for integers.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Quotient[a, b]` (floor). `quotient(-7, 5)` is -2. Only explicit integers; division by zero is an error.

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
```
```text
17
```

## Related functions

[`mod`](mod.md) · [`floor`](floor.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
