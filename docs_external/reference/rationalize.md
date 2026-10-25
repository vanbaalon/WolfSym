# rationalize

> `rationalize(x)`  
> x, unchanged (script numbers are already exact rationals).

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Rationalize[x]` turns approximate numbers into rationals. Decimal literals are rejected by the script parser (exactness), so there is nothing to convert: `rationalize` is the identity, accepted for portability. It does not convert the output of `N`.

## Examples

### Basic examples

```ws
rationalize(1/3)
rationalize(x/2)
```
```text
1/3
x / 2
```

### Scope

```ws
rationalize(sqrt(2))
```
```text
sqrt(2)
```

## Related functions

[`chop`](chop.md) · [`N`](N.md) · [`rational`](rational.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
