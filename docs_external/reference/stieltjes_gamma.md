# stieltjes_gamma

> `stieltjes_gamma(n, a=None)`  
> Stieltjes constant gamma_n(a): the regular Laurent coefficients of Hurwitz zeta at s=1.

*Module:* `wolfsymb`

## Details

- zeta(s,a) = 1/(s-1) + sum_n (-1)^n gamma_n(a) (s-1)^n/n!; the one-argument form is a=1, with gamma_0 = EulerGamma. Other values keep an exact head.
- Numerical values through Arb. Laurent series of hurwitz_zeta at s=1 are written with these constants.

## Examples

### Basic examples

```ws
stieltjesGamma(1)
```
```text
stieltjesGamma(1)
```

```python
stieltjes_gamma(0), stieltjes_gamma(1)
```
```text
= (EulerGamma, stieltjesGamma(1))
```

```python
evaluate(stieltjes_gamma(1),backend="arb",digits=30)
```
```text
= -0.0728158454836767248605863758749
```

```python
series(hurwitz_zeta(1+x,3),x,0,1)
```
```text
= 1 / x - polygamma(0, 3) - x * stieltjesGamma(1, 3) + O(x^2)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `a` |  | `None` |  |

## Errors

- `E_DOMAIN`: outside the documented domain or degree/index bounds

## Algorithms and credits

Native Arb/FLINT evaluation. Operation support and benchmark evidence: [Stage 4 report](../development/physics-stage4-report.md).

## Related functions

[`evaluate`](evaluate.md) · [`series`](series.md) · [`diff`](diff.md) · [`function_expand`](function_expand.md)

## Guides

[Physics special functions](guide-physics-special-functions.md)
