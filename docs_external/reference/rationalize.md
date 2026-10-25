# rationalize

> `rationalize(x)`  
> a rational p/q with |x - p/q| < 10^-4/q^2 if one exists, else x unchanged.
>
> `rationalize(x, dx)`  
> the rational with the smallest denominator within dx of x; dx = 0 converts exactly.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Rationalize[x]` and `Rationalize[x, dx]`. The input is an approximate number, a numerical ball such as `N(pi)` (decimal literals are rejected by the parser). `rationalize(x)` follows Mathematica's rule: a rational within 10^-4/q^2 exists only if the number really is close to a simple fraction, so `rationalize(N(pi))` stays as it is while `rationalize(N(1/3))` is 1/3.
- `rationalize(x, dx)` gives the fraction of smallest denominator in [x - dx, x + dx]: `rationalize(N(pi), 1/100)` is 22/7. With dx = 0 the ball is converted exactly. Exact arguments are returned unchanged.

## Examples

### Basic examples

```ws
rationalize(N(1/3))
rationalize(N(pi), 1/100)
rationalize(N(sqrt(2)), 1/100)
```
```text
1/3
22/7
17/12
```

### Scope

```ws
rationalize(N(pi))
rationalize(N(pi), 0)
rationalize(1/3)
rationalize(sqrt(2))
```
```text
3.1415926535897932385
6283185307179586477/2000000000000000000
1/3
sqrt(2)
```

## Related functions

[`chop`](chop.md) · [`N`](N.md) · [`rational`](rational.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
