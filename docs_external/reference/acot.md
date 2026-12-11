# acot

> `acot(z)`  
> atan(1/z): Mathematica's ArcCot[z] on its principal branch.

*Module:* `wolfsymb.script`

## Details

- Written as `atan(1/z)`, so derivatives, integrals and simplification use the rules of `atan`.
- Mathematica: `ArcCot[z]` (the bridge and `from_mathematica` read it as `atan(1/z)`).
- Antiderivatives by parts, `x g(1/x) - int x g'(1/x) (-1/x^2) dx`, are verified by differentiation (checked against Mathematica); `ArcSech`'s is not verified yet and stays refused.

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

## Related functions

[`atan`](atan.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
