# gcd

> `gcd(a, b, ...)`  
> the greatest common divisor of integers or rationals.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `GCD[a, b, ...]`. Arguments are integers or rationals (`gcd(1/2, 1/3)` is 1/6); a symbolic argument leaves the call unevaluated. For polynomials use `gcd_poly` from the Python API.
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
gcd(1/2, 1/3)
gcd(x, 2)
```
```text
2
5
1/6
gcd(x, 2)
```

## Related functions

[`lcm`](lcm.md) · [`mod`](mod.md) · [`gcd_poly`](gcd_poly.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
