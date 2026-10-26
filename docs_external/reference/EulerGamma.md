# EulerGamma

> `EulerGamma`  
> the Euler–Mascheroni constant γ_E = 0.5772…

*Module:* `wolfsymb`

## Details

- A `constant` node; it appears in series of `Gamma` and `polygamma` and is `stieltjesGamma(0)`.
- FacetIR and Mathematica `EulerGamma`, LaTeX `\gamma_{E}`, SymPy `EulerGamma`. The name is protected (`gamma` is free for symbols; the Gamma function is `gamma(x)`).

## Examples

### Basic examples

```python
series(gamma(1 + x), x, 0, 2)
```
```text
= 1 - EulerGamma * x + x^2 * (EulerGamma^2 / 2 + zeta(2) / 2) + O(x^3)
```

```python
evaluate(EulerGamma, backend='arb', digits=30).real
```
```text
= 0.577215664901532860606512090082
```

### Scope

```python
latex(EulerGamma + 1)
```
```text
= \gamma_{E} + 1
```

## Related functions

[`pi`](pi.md) · [`E`](E.md) · [`Catalan`](Catalan.md) · [`gamma`](gamma.md) · [`polygamma`](polygamma.md) · [`series`](series.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
