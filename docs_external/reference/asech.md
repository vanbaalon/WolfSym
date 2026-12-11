# asech

> `asech(z)`  
> acosh(1/z): Mathematica's ArcSech[z] on its principal branch.

*Module:* `wolfsymb.script`

## Details

- Written as `acosh(1/z)`, so derivatives, integrals and simplification use the rules of `acosh`.
- Mathematica: `ArcSech[z]` (the bridge and `from_mathematica` read it as `acosh(1/z)`).
- Antiderivatives by parts, `x g(1/x) - int x g'(1/x) (-1/x^2) dx`, are verified by differentiation (checked against Mathematica); `ArcSech`'s is not verified yet and stays refused.

## Examples

### Basic examples

```ws
asech(2)
```
```text
acosh(1/2)
```

```ws
diff(asech(x), x)
```
```text
-1 / (x^2 * sqrt(1 / x - 1) * sqrt(1 / x + 1))
```

## Related functions

[`acosh`](acosh.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
