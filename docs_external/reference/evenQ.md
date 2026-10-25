# evenQ

> `evenQ(n)`  
> true if n is an even integer; false for any non-number.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `EvenQ[n]`. A symbolic argument gives false (no assumptions are consulted). A non-integer rational number is an error.
- Usable as a condition in `cond` guards.

## Examples

### Basic examples

```ws
evenQ(4)
evenQ(7)
evenQ(x)
```
```text
true
false
false
```

### Scope

```ws
evenQ(10)
evenQ(-6)
```
```text
true
true
```

## Related functions

[`oddQ`](oddQ.md) · [`mod`](mod.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
