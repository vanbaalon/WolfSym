# hyperint.hyperlogIntegrate

> `hyperint.hyperlogIntegrate(f, x)`  
> ∫₀¹ f dx by hyperlogarithms.
>
> `hyperint.hyperlogIntegrate(f, x, a, b, sample=None)`  
> ∫_a^b f dx (b may be oo), exact and not simplified; raises `hyperint.NotReducible` when f is not linearly reducible here.

*Module:* `wolfsymb.hyperint`

## Details

- The integrand is written as Σ R(x) G(w; x) with hyperlogarithms G (`hyperint.toHyperlogs`); log, `hpl`, `mpl`, `polyLog`, atan and asin are accepted. The primitive is computed in the shuffle algebra; the value is the shuffle-regularised value at b minus the value at a. Intervals [0, 1], [a, b] and [0, ∞).
- Constants: multiple zeta values and alternating sums reduced to the Data Mine basis (`zeta_reduce`), Dirichlet β values (Catalan's G), dilogarithms at points of Q(i) such as (1 ± i)/2, else mpl(1, …). `integrate` simplifies the result and, when it still contains mpl(1, …), may replace it by a numerically identified simpler form (W_IDENTIFIED, the exact form kept in the message data).
- Square roots are removed when they are perfect squares or by one of the substitutions for √(1 − t²), √t, √(1 − t), √(t(1 − t)). Letters outside the radicals (an irreducible cubic denominator) raise NotReducible.

## Examples

### Basic examples

```python
hyperlogIntegrate(log(x)*log(1 - x)/x, x)
```
```text
= zeta(3)
```

```python
hyperlogIntegrate(log(x)**2/(1 + x**2), x, 0, oo)
```
```text
= pi^3 / 8
```

```python
simplify(hyperlogIntegrate(log(1 + x)/(1 + x**2), x, 0, 1))
```
```text
= pi * log(2) / 8
```

### Options

```python
hyperlogIntegrate(log(x)*log(1 - x)/x, x, 0, 1, sample=None)
```
```text
= zeta(3)
```

### Properties and relations

```python
# through integrate (simplified and verified)
integrate(hpl(x, 0, 1)**2/x, x, 0, 1)
```
```text
= pi^2 * zeta(3) / 3 - 3 * zeta(5)
```

```python
integrate(atan(x)/x, x, 0, 1)
```
```text
= Catalan
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `sample` |  | `None` | values of the parameters (for parametric integrands): they decide the branches and the signs of letters; None: parameter-free |

## Algorithms and credits

- E. Panzer, "Algorithms for the symbolic integration of hyperlogarithms with applications to Feynman integrals",
  Comput. Phys. Commun. 188 (2015) 148-166, [arXiv:1403.3385](https://arxiv.org/abs/1403.3385) (linear reducibility,
  regularised values).
- F. Brown, "The massless higher-loop two-point function", Commun. Math. Phys. 287 (2009) 925-958.
- MZV reduction: the Data Mine basis (J. Blümlein, D. J. Broadhurst, J. A. M. Vermaseren, 2010).

## Related functions

[`hyperint.iteratedIntegral`](hyperint.iteratedIntegral.md) · [`hyperint.toHyperlogs`](hyperint.toHyperlogs.md) · [`hyperint.hyperlogValue`](hyperint.hyperlogValue.md) · [`mpl`](mpl.md) · [`hpl`](hpl.md) · [`zeta_reduce`](zeta_reduce.md) · [`integrate`](integrate.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)
