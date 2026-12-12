# acsc

> `acsc(z)`  
> asin(1/z): Mathematica's ArcCsc[z] on its principal branch.

*Module:* `wolfsymb.script`

## Details

- Written as `asin(1/z)`, so derivatives, integrals and simplification use the rules of `asin`.
- Mathematica: `ArcCsc[z]` (the bridge and `from_mathematica` read it as `asin(1/z)`).
- Antiderivatives by parts, `P g(1/x) - int P g'(1/x) (-1/x^2) dx` with `P` the antiderivative of a constant or rational multiplier (so `x^2 asech(x)` integrates too); the remainder is verified by differentiation, and `asech` uses Mathematica's whole-plane form of its derivative, `-1/(z (1 + z) sqrt((1 - z)/(1 + z)))`.

## Examples

### Basic examples

```ws
acsc(2)
```
```text
pi / 6
```

```ws
diff(acsc(x), x)
```
```text
-1 / (x^2 * sqrt(1 - 1 / x^2))
```

```ws
integrate(acsc(x), x)
```
```text
x * asin(1 / x) + atanh(sqrt(1 - 1 / x^2))
```

```ws
integrate(x^2 * acsc(x), x)
```
```text
x^3 * asin(1 / x) / 3 + log(2 * x^2 + 2 * sqrt(x^2 * (x^2 - 1)) - 1) / 12 + sqrt(x^2 * (x^2 - 1)) / 6
```

## Related functions

[`asin`](asin.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
