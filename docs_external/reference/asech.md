# asech

> `asech(z)`  
> acosh(1/z): Mathematica's ArcSech[z] on its principal branch.

*Module:* `wolfsymb.script`

## Details

- Written as `acosh(1/z)`, so derivatives, integrals and simplification use the rules of `acosh`.
- Mathematica: `ArcSech[z]` (the bridge and `from_mathematica` read it as `acosh(1/z)`).
- Antiderivatives by parts, `P g(1/x) - int P g'(1/x) (-1/x^2) dx` with `P` the antiderivative of a constant or rational multiplier (so `x^2 asech(x)` integrates too); the remainder is verified by differentiation, and `asech` uses Mathematica's whole-plane form of its derivative, `-1/(z (1 + z) sqrt((1 - z)/(1 + z)))`.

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

```ws
integrate(asech(x), x)
```
```text
x * acosh(1 / x) + asin(x)
```

```ws
integrate(x^2 * asech(x), x)
```
```text
(2 * x^3 * acosh(1 / x) - x * sqrt(1 - x^2) + asin(x)) / 6
```

## Related functions

[`acosh`](acosh.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
