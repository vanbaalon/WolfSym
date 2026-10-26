# hypergeom.hyper_laurent

> `hypergeom.hyper_laurent(F, parameter, around, order=2)`  
> the Laurent jet of F in ε = parameter − around: coefficients (functions of z) with closed forms where known, exact series and numerical values.

*Module:* `wolfsymb.hypergeom`

## Details

- Each coefficient: `closed_form` (residue, value, terminating polynomial, Gauss Γ/ψ/ζ jets at z = 1), `series(N)` (exact, the coefficients are rational in ε), `general_term` (symbolic n, polygamma), `evaluate(values, z, dps)` (mpmath; a Cauchy integral in the parameter beyond |z| < 1).

## Examples

### Basic examples

```python
jet = hyper_laurent(F, c, 0, order=1)
jet.coefficients
```
```text
= {-1: JetCoefficient(eps^-1: a * b * z * hypergeometric2F1(a + 1, b + 1, 2, z)), 0: JetCoefficient(eps^0: <series>), 1: JetCoefficient(eps^1: <series>)}
```

```python
jet[-1].series(3)
```
```text
= a * b * z + z^2 * (a^2 * b^2 / 2 + a^2 * b / 2 + a * b^2 / 2 + a * b / 2)
```

```python
jet.evaluate({a: Fraction(1, 3), b: Fraction(2, 7)}, z=Fraction(1, 2), dps=20)
```
```text
= {-1: mpf('0.084882759063071844359988010006977843196721779620861659'), 0: mpf('0.95022220639287693504098745144030568334025600089548706'), 1: mpf('0.057947411909676461224359260950462413114677519535943103')}
```

### Scope

```python
hyper_laurent(hyper_family([a, b], [c], 1), c, a + b + 1, order=1)[1].closed_form
```
```text
= (Gamma(a + b + 1) * polygamma(0, a + b + 1) - EulerGamma * Gamma(a + b + 1) - Gamma(a + b + 1) * polygamma(0, a + 1) - Gamma(a + b + 1) * polygamma(0, b + 1)) / (Gamma(a + 1) * Gamma(b + 1))
```

### Possible issues

2F1 at z = 1 with Re(c - a - b) <= 0 diverges: no Gauss quotient value


```python
try:
    hyper_laurent(hyper_family([Fraction(1, 3), Fraction(2, 7)], [c], 1), c, Fraction(13, 21), order=0)
except Exception as e:
    print(type(e).__name__)
```
```text
ParameterPole
```

### Scripts

```ws
hyperLaurent(hypergeometric2F1(a, b, c, z), c, 0, -1)
```
```text
a * b * z * hypergeometric2F1(a + 1, b + 1, 2, z) / eps
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `order` | int | `2` | jet = hyper_laurent(hyper_family([a, b], [c], z), parameter=c, around=0, order=1) jet.pole_order, jet[-1].closed_form # 1, a b z 2F1(a+1, b+1; 2; z) |

## Errors

- `E_PARAMETER_POLE`: a divergent Gauss sum, or a lower parameter fixed at a pole

## Algorithms and credits

- Regularized families: DLMF 15.2.2, 15.2.3_5 (2F1~ at c = −m), 16.2.5; poles counted from the zeros of the
  Pochhammer factors of every series coefficient (terminating upper parameters cut the series).
- Resonant connection formulas: DLMF 15.8.4 (generic), 15.8.10 (c − a − b = m), 15.8.8 (a − b = m at ∞): the
  two parts are expanded in δ with Gamma/polygamma jets (the series engine) for a symbolic index and their
  negative orders shown to cancel after normalising Gamma arguments with integer offsets (HGE §6.2).
- Gauss's sum 2F1(a, b; c; 1) = Γ(c)Γ(c − a − b)/(Γ(c − a)Γ(c − b)) for Re(c − a − b) > 0 (DLMF 15.4.20).

## Related functions

[`hypergeom.hyper_poles`](hypergeom.hyper_poles.md) · [`hypergeom.hyper_parameter_limit`](hypergeom.hyper_parameter_limit.md)

## Guides

[Hypergeometric shifts, poles and limits](guide-hypergeometric-symbolic.md)
