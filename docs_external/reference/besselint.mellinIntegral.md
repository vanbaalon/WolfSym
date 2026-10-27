# besselint.mellinIntegral

> `besselint.mellinIntegral(f, x, assume=None)`  
> ∫₀^∞ f dx for c x^s B(a x), B = K, J, Y, or a product of two equal-argument K or J, by the Mellin table.

*Module:* `wolfsymb.besselint`

## Details

- ∫₀^∞ x^(μ−1) K_ν(ax) dx = 2^(μ−2) a^(−μ) Γ((μ−ν)/2) Γ((μ+ν)/2) (Re μ > |Re ν|); J_ν: 2^(μ−1) a^(−μ) Γ((ν+μ)/2)/Γ((ν−μ)/2 + 1) (−Re ν < Re μ < 3/2); Y_ν; products K_μ K_ν (G&R 6.576.4) and J_μ J_ν (G&R 6.574.2) with equal arguments. The conditions are recorded (the result of `integrate` is piecewise in them unless an assumption was given) and the value is checked against numerical quadrature.
- `integrate` calls this route before the antiderivative route; the value returned here is not yet verified.

## Examples

### Basic examples

```python
mellinIntegral(besselK(0, x), x)
```
```text
= pi / 2
```

```python
mellinIntegral(x**3*besselK(0, x), x)
```
```text
= 4
```

### Options

```python
mellinIntegral(x**a*besselK(0, b*x), x, assume='a > 0 && b > 0')
```
```text
= 2^(a - 1) * b^(-(a + 1)) * Gamma((a + 1) / 2)^2
```

### Properties and relations

```python
integrate(x**Fraction(1, 2)*besselK(0, x), x, 0, oo)
```
```text
= sqrt(2) * Gamma(3/4)^2 / 2
```

```python
integrate(besselK(0, x)**2, x, 0, oo)  # pi^2/4
```
```text
= pi^2 / 4
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `assume` |  | `None` | region of the parameters, as for `integrate` |

## Related functions

[`integrate`](integrate.md) · [`telescoping.holonomicODE`](telescoping.holonomicODE.md) · [`besselJ`](besselJ.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)
