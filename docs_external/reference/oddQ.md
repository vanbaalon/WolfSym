# oddQ

> `oddQ(n)`  
> true if n is an odd integer; false for any non-number.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `OddQ[n]`. Negative odd integers are odd (`oddQ(-3)` is true). A symbol gives false, and so does a non-integer rational.

## Examples

### Basic examples

```ws
oddQ(7)
oddQ(-3)
oddQ(x)
```
```text
true
true
false
```

### Scope

```ws
oddQ(10)
oddQ(2^10 + 1)
oddQ(1/2)
```
```text
false
true
false
```

## Related functions

[`evenQ`](evenQ.md) · [`mod`](mod.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
