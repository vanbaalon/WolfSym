# Catalan

> `Catalan`  
> Catalan's constant G = β(2) = Σ (−1)^k/(2k + 1)² = 0.9159655941…

*Module:* `wolfsymb`

## Details

- A `constant` node (like `pi` and `EulerGamma`): FacetIR and Mathematica `Catalan`, LaTeX `G`, SymPy `Catalan`, certified values by Arb (`arb_const_catalan`). The name is protected.
- Results of definite integrals (hyperlogarithms, moments of K and E, creative telescoping) and of sums use it: ∫₀¹ atan(x)/x dx = Catalan, ∫₀¹ K(k²) dk = 2 Catalan, Σ (−1)^k/(2k + 1)² = Catalan; simplify writes polygamma(1, 1/4) = π² + 8 Catalan and polygamma(1, 3/4) = π² − 8 Catalan.

## Examples

### Basic examples

```python
evaluate(Catalan, backend='arb', digits=30).real
```
```text
= 0.915965594177219015054603514932
```

```python
latex(Catalan), to_mathematica(Catalan)
```
```text
= ('G', 'Catalan')
```

### Scope

```python
integrate(atan(x)/x, x, 0, 1)
```
```text
= Catalan
```

```python
simplify(polygamma(1, Fraction(1, 4)) - pi**2)
```
```text
= 8 * Catalan
```

### Scripts

```ws
N(Catalan, 20)
sum[k : 0 .. inf]((-1)^k/(2 k + 1)^2)
integrate(atan(x)/x, x, 0, 1)
```
```text
0.91596559417721901505
Catalan
Catalan
```

## Related functions

[`pi`](pi.md) · [`EulerGamma`](EulerGamma.md) · [`polygamma`](polygamma.md) · [`integrate`](integrate.md) · [`trig.exact_values`](trig.exact_values.md) · [`definite.dirichletBeta`](definite.dirichletBeta.md) · [`summation.closed_sum`](summation.closed_sum.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
