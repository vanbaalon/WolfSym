# exponent

> `exponent(e, x)`  
> the highest power of x in the expanded polynomial e (0 for e = 0 or free of x).

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Exponent[e, x]` (the degree). Mathematica gives `-Infinity` for 0; here it is 0, and there is no third argument (`Min`).

## Examples

### Basic examples

```ws
exponent(x^3 + 2x, x)
exponent(y, x)
```
```text
3
0
```

### Scope

```ws
exponent((x + 1)^5 (x - 1), x)
exponent(x^2 y^3, y)
```
```text
6
3
```

## Related functions

[`coefficientList`](coefficientList.md) · [`degree`](degree.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
