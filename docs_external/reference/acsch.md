# acsch

> `acsch(z)`  
> asinh(1/z): Mathematica's ArcCsch[z] on its principal branch.

*Module:* `wolfsymb.script`

## Details

- Written as `asinh(1/z)`, so derivatives, integrals and simplification use the rules of `asinh`.
- Mathematica: `ArcCsch[z]` (the bridge and `from_mathematica` read it as `asinh(1/z)`).
- Antiderivatives by parts, `x g(1/x) - int x g'(1/x) (-1/x^2) dx`, are verified by differentiation (checked against Mathematica); `ArcSech`'s is not verified yet and stays refused.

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

## Related functions

[`asinh`](asinh.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
