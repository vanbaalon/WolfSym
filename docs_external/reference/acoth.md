# acoth

> `acoth(z)`  
> atanh(1/z): Mathematica's ArcCoth[z] on its principal branch.

*Module:* `wolfsymb.script`

## Details

- Written as `atanh(1/z)`, so derivatives, integrals and simplification use the rules of `atanh`.
- Mathematica: `ArcCoth[z]` (the bridge and `from_mathematica` read it as `atanh(1/z)`).
- Antiderivatives by parts, `x g(1/x) - int x g'(1/x) (-1/x^2) dx`, are verified by differentiation (checked against Mathematica); `ArcSech`'s is not verified yet and stays refused.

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

## Related functions

[`atanh`](atanh.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
