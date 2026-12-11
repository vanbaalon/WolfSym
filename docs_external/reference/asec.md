# asec

> `asec(z)`  
> acos(1/z): Mathematica's ArcSec[z] on its principal branch.

*Module:* `wolfsymb.script`

## Details

- Written as `acos(1/z)`, so derivatives, integrals and simplification use the rules of `acos`.
- Mathematica: `ArcSec[z]` (the bridge and `from_mathematica` read it as `acos(1/z)`).
- Antiderivatives by parts, `x g(1/x) - int x g'(1/x) (-1/x^2) dx`, are verified by differentiation (checked against Mathematica); `ArcSech`'s is not verified yet and stays refused.

## Examples

### Basic examples

```ws
asec(2)
```
```text
pi / 3
```

```ws
diff(asec(x), x)
```
```text
1 / (x^2 * sqrt(1 - 1 / x^2))
```

```ws
integrate(asec(x), x)
```
```text
x * acos(1 / x) - atanh(sqrt(1 - 1 / x^2))
```

## Related functions

[`acos`](acos.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
