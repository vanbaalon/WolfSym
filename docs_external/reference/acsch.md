# acsch

> `acsch(z)`  
> asinh(1/z): Mathematica's ArcCsch[z] on its principal branch.

*Module:* `wolfsymb.script`

## Details

- Written as `asinh(1/z)`, so derivatives, integrals and simplification use the rules of `asinh`.
- Mathematica: `ArcCsch[z]` (the bridge and `from_mathematica` read it as `asinh(1/z)`).
- Antiderivatives by parts, `P g(1/x) - int P g'(1/x) (-1/x^2) dx` with `P` the antiderivative of a constant or rational multiplier (so `x^2 asech(x)` integrates too); the remainder is verified by differentiation, and `asech` uses Mathematica's whole-plane form of its derivative, `-1/(z (1 + z) sqrt((1 - z)/(1 + z)))`.

## Examples

### Basic examples

```ws
acsch(2)
```
```text
asinh(1/2)
```

```ws
diff(acsch(x), x)
```
```text
-1 / (x^2 * sqrt(1 / x^2 + 1))
```

```ws
integrate(acsch(x), x)
```
```text
x * asinh(1 / x) + atanh(sqrt(1 / x^2 + 1))
```

```ws
integrate(x^2 * acsch(x), x)
```
```text
x^3 * asinh(1 / x) / 3 - log(2 * x^2 + 2 * sqrt(x^4 + x^2) + 1) / 12 + sqrt(x^4 + x^2) / 6
```

## Related functions

[`asinh`](asinh.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
