# gcd

> `gcd(a, b, ...)`  
> the greatest common divisor of integers.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `GCD[a, b, ...]`. Arguments must be explicit integers (a symbol is an error); for polynomials use `gcd_poly` from the Python API.
- The result is non-negative.

## Examples

### Basic examples

```ws
gcd(12, 18)
gcd(12, 18, 30)
```
```text
6
6
```

### Scope

```ws
gcd(-4, 6)
gcd(0, 5)
```
```text
2
5
```

## Related functions

[`lcm`](lcm.md) · [`mod`](mod.md) · [`gcd_poly`](gcd_poly.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
