# stieltjesGamma

> `stieltjesGamma(n)`  
> the Stieltjes constant γ_n, the coefficients of the Laurent series ζ(s) = 1/(s − 1) + Σ (−1)^n γ_n (s − 1)^n / n!.

*Module:* `wolfsymb`

## Details

- A built-in head without a Python constructor: write it as `parse("stieltjesGamma(n)")`, in scripts as `stieltjesGamma(n)`; Mathematica: `StieltjesGamma[n]`.
- `stieltjesGamma(0)` is `EulerGamma` at L0; other values stay symbolic. Numerical values (real, certified) come from Arb.
- It appears in the series of `zeta` at s = 1.

## Examples

### Basic examples

```python
parse('stieltjesGamma(0)'), parse('stieltjesGamma(1)')
```
```text
= (EulerGamma, stieltjesGamma(1))
```

```python
evaluate(parse('stieltjesGamma(1)'), backend='arb', digits=20)
```
```text
= -0.072815845483676724861
```

### Applications

```python
s = symbol('s')
series(zeta(s), s, 1, 2)
```
```text
= 1 / (s - 1) + EulerGamma - stieltjesGamma(1) * (s - 1) + stieltjesGamma(2) * (s - 1)^2 / 2 + O((s - 1)^3)
```

### Properties and relations

```python
from_mathematica('StieltjesGamma[2]'), to_mathematica(parse('stieltjesGamma(2)'))
```
```text
= (stieltjesGamma(2), 'StieltjesGamma[2]')
```

## Algorithms and credits

Numerical values: Arb's `acb_dirichlet_stieltjes` (F. Johansson, I. V. Blagouchine, "Computing Stieltjes constants using complex integration", Math. Comp. 88 (2019)).

## Related functions

[`EulerGamma`](EulerGamma.md) · [`zeta`](zeta.md) · [`series`](series.md) · [`evaluate`](evaluate.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
