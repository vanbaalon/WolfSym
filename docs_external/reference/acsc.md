# acsc

> `acsc(z)`  
> asin(1/z): Mathematica's ArcCsc[z] on its principal branch.

*Module:* `wolfsymb.script`

## Details

- Written as `asin(1/z)`, so derivatives, integrals and simplification use the rules of `asin`.
- Mathematica: `ArcCsc[z]` (the bridge and `from_mathematica` read it as `asin(1/z)`).
- Antiderivatives by parts, `x g(1/x) - int x g'(1/x) (-1/x^2) dx`, are verified by differentiation (checked against Mathematica); `ArcSech`'s is not verified yet and stays refused.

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

## Related functions

[`asin`](asin.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
