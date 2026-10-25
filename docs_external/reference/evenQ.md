# evenQ

> `evenQ(n)`  
> true if n is an even integer; false for any non-number.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `EvenQ[n]`. A symbolic argument gives false (no assumptions are consulted), and so does a non-integer rational (`evenQ(1/2)`).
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
evenQ(1/2)
```
```text
true
true
false
```

## Related functions

[`oddQ`](oddQ.md) · [`mod`](mod.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
