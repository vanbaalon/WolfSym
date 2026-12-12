# acot

> `acot(z)`  
> atan(1/z): Mathematica's ArcCot[z] on its principal branch.

*Module:* `wolfsymb.script`

## Details

- Written as `atan(1/z)`, so derivatives, integrals and simplification use the rules of `atan`.
- Mathematica: `ArcCot[z]` (the bridge and `from_mathematica` read it as `atan(1/z)`).
- Antiderivatives by parts, `P g(1/x) - int P g'(1/x) (-1/x^2) dx` with `P` the antiderivative of a constant or rational multiplier (so `x^2 asech(x)` integrates too); the remainder is verified by differentiation, and `asech` uses Mathematica's whole-plane form of its derivative, `-1/(z (1 + z) sqrt((1 - z)/(1 + z)))`.

## Examples

### Basic examples

```ws
acot(2)
```
```text
atan(1/2)
```

```ws
diff(acot(x), x)
```
```text
-1 / (x^2 * (1 / x^2 + 1))
```

```ws
integrate(acot(x), x)
```
```text
x * atan(1 / x) - log(1 / x) + log(1 / x^2 + 1) / 2
```

```ws
integrate(x^2 * acot(x), x)
```
```text
(2 * x^3 * atan(1 / x) + x^2 + 2 * log(1 / x) - log(1 / x^2 + 1)) / 6
```

## Related functions

[`atan`](atan.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
