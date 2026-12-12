# acoth

> `acoth(z)`  
> atanh(1/z): Mathematica's ArcCoth[z] on its principal branch.

*Module:* `wolfsymb.script`

## Details

- Written as `atanh(1/z)`, so derivatives, integrals and simplification use the rules of `atanh`.
- Mathematica: `ArcCoth[z]` (the bridge and `from_mathematica` read it as `atanh(1/z)`).
- Antiderivatives by parts, `P g(1/x) - int P g'(1/x) (-1/x^2) dx` with `P` the antiderivative of a constant or rational multiplier (so `x^2 asech(x)` integrates too); the remainder is verified by differentiation, and `asech` uses Mathematica's whole-plane form of its derivative, `-1/(z (1 + z) sqrt((1 - z)/(1 + z)))`.

## Examples

### Basic examples

```ws
acoth(2)
```
```text
atanh(1/2)
```

```ws
diff(acoth(x), x)
```
```text
-1 / (x^2 * (1 - 1 / x^2))
```

```ws
integrate(acoth(x), x)
```
```text
x * atanh(1 / x) + log(x^2 - 1) / 2
```

```ws
integrate(x^2 * acoth(x), x)
```
```text
(2 * x^3 * atanh(1 / x) + x^2 + log(x^2 - 1)) / 6
```

## Related functions

[`atanh`](atanh.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
