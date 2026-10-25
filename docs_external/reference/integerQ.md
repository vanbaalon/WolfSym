# integerQ

> `integerQ(e)`  
> true when e is an exact integer.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `IntegerQ[e]`. False for rationals that are not integers, for symbols and for any other expression (no assumptions are consulted): `integerQ(4/2)` is true because 4/2 is 2, and a numerical enclosure is not an exact integer (`integerQ(N(2))` is false).
- Usable as a condition in `cond` guards and as a test in patterns, `cond(?n, integerQ(n))`.

## Examples

### Basic examples

```ws
integerQ(4)
integerQ(1/2)
integerQ(x)
```
```text
true
false
false
```

### Scope

```ws
integerQ(4/2)
integerQ(N(2))
integerQ(sqrt(2))
```
```text
true
false
false
```

### Properties and relations

```ws
select({1, 1/2, 2, x, 3}, integerQ)
count({1, 1/2, 2, x}, cond(?n, integerQ(n)))
```
```text
{1, 2, 3}
2
```

## Related functions

[`numberQ`](numberQ.md) · [`evenQ`](evenQ.md) · [`oddQ`](oddQ.md) · [`listQ`](listQ.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
