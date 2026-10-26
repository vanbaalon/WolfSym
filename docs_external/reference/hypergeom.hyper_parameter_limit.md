# hypergeom.hyper_parameter_limit

> `hypergeom.hyper_parameter_limit(F, {c: c0})`  
> the limit at a parameter point: the value, the cancelled series (removable) or the closed form of a regularized family at a lower pole; ParameterPole for an ordinary function at a pole.
>
> `hypergeom.hyper_parameter_limit(F, constraint=c - a - b, value=m)`  
> 2F1 near z = 1 at the resonance c − a − b = m, the connection formula expanded as a whole (logarithms); `constraint=b - a` for z = ∞.

*Module:* `wolfsymb.hypergeom`

## Details

- The ordinary function is never replaced silently by the regularized one.
- `at=1` / `at=oo` with values on the resonant locus, `order` > 0 for higher δ-coefficients; `ResonantLimit.term(K)`, `.expr(N)`, `.evaluate(z, values, dps)`, `has_valid_combined_laurent_expansion` (the negative δ-orders cancel identically).
- `approach="analytic"` and `branch="principal"` are the only implemented choices.

## Examples

### Basic examples

```python
hyper_parameter_limit(hyper_family([a, b], [c], z, regularized=True), {c: 0})
```
```text
= ParameterLimit(Regular: a * b * z * hypergeometric2F1Regularized(a + 1, b + 1, 2, z))
```

```python
hyper_parameter_limit(hyper_family([c, b], [c], z), {c: -1}).series(3)
```
```text
= z^2 * (b^2 / 2 + b / 2) + b * z + 1
```

### Scope

```python
lim = hyper_parameter_limit(F, constraint=c - a - b, value=1)
lim.term(1)
```
```text
= (Gamma(a + 1) * Gamma(a + b + 1) * Gamma(b + 1) * log(1 - z) - 2 * Gamma(a + 1) * Gamma(a + b + 1) * Gamma(b + 1) * polygamma(0, 1) + Gamma(a + 1) * Gamma(a + b + 1) * Gamma(b + 1) * polygamma(0, a + 1) + Gamma(a + 1) * Gamma(a + b + 1) * Gamma(b + 1) * polygamma(0, b + 1) - Gamma(a + 1) * Gamma(a + b + 1) * Gamma(b + 1)) / (a * b * Gamma(a)^2 * Gamma(b)^2)
```

```python
hyper_parameter_limit(F, {c: a + b}, at=1, order=1).has_valid_combined_laurent_expansion
```
```text
= True
```

```python
lim = hyper_parameter_limit(F, constraint=b - a, value=2, approach='analytic', branch='principal')
lim.evaluate(z=-3, values={a: Fraction(1, 3), c: Fraction(2, 7)}, dps=20)
```
```text
= -0.045992801753230710732903774938427656943187499588979
```

### Possible issues

```python
try:
    hyper_parameter_limit(F, {c: 0})
except Exception as e:
    print(type(e).__name__)
```
```text
ParameterPole
```

### Scripts

```ws
hyperParameterLimit(hypergeometric2F1Regularized(a, b, c, z), c -> 0)
```
```text
a * b * z * hypergeometric2F1Regularized(a + 1, b + 1, 2, z)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `values` |  | `None` | The limit of F as parameters approach ``values`` ({parameter: value}). - Regular point: the function there; Removable: the cancelled series (a ParameterLimit with the jet); a regularized family at a lower-parameter pole: the closed form prod (a)_{m+1} X^{m+1} pFq~(a+m+1; b'+m+1, m+2; X); an ordinary function at a pole raises ParameterPole (with the order and the residue in ``data``) — never silently replaced by the regularized family (HGE §12.2). - ``at=1`` / ``at=oo`` (2F1): the resonant limit of the connection formula at z = 1 (c - a - b -> m) or z = oo (a - b -> m), expanded as a whole (a ResonantLimit; ``order`` > 0 also gives the higher coefficients in delta). |
| `constraint` |  | `None` | ``constraint=c - a - b, value=m`` is the same request in HGE §12.2's form. |
| `value` |  | `None` | ``constraint=c - a - b, value=m`` is the same request in HGE §12.2's form. |
| `at` |  | `None` | - Regular point: the function there; Removable: the cancelled series (a ParameterLimit with the jet); a regularized family at a lower-parameter pole: the closed form prod (a)_{m+1} X^{m+1} pFq~(a+m+1; b'+m+1, m+2; X); an ordinary function at a pole raises ParameterPole (with the order and the residue in ``data``) — never silently replaced by the regularized family (HGE §12.2). - ``at=1`` / ``at=oo`` (2F1): the resonant limit of the connection formula at z = 1 (c - a - b -> m) or z = oo (a - b -> m), expanded as a whole (a ResonantLimit; ``order`` > 0 also gives the higher coefficients in delta). |
| `order` | int | `0` | - Regular point: the function there; Removable: the cancelled series (a ParameterLimit with the jet); a regularized family at a lower-parameter pole: the closed form prod (a)_{m+1} X^{m+1} pFq~(a+m+1; b'+m+1, m+2; X); an ordinary function at a pole raises ParameterPole (with the order and the residue in ``data``) — never silently replaced by the regularized family (HGE §12.2). - ``at=1`` / ``at=oo`` (2F1): the resonant limit of the connection formula at z = 1 (c - a - b -> m) or z = oo (a - b -> m), expanded as a whole (a ResonantLimit; ``order`` > 0 also gives the higher coefficients in delta). |
| `approach` | str | `'analytic'` |  |
| `branch` | str | `'principal'` |  |

## Errors

- `E_PARAMETER_POLE`: the ordinary function has a pole at the point
- `E_RESONANCE`: poles.connection_formula at a resonant point (use the resonant limit)

## Algorithms and credits

- Regularized families: DLMF 15.2.2, 15.2.3_5 (2F1~ at c = −m), 16.2.5; poles counted from the zeros of the
  Pochhammer factors of every series coefficient (terminating upper parameters cut the series).
- Resonant connection formulas: DLMF 15.8.4 (generic), 15.8.10 (c − a − b = m), 15.8.8 (a − b = m at ∞): the
  two parts are expanded in δ with Gamma/polygamma jets (the series engine) for a symbolic index and their
  negative orders shown to cancel after normalising Gamma arguments with integer offsets (HGE §6.2).
- Gauss's sum 2F1(a, b; c; 1) = Γ(c)Γ(c − a − b)/(Γ(c − a)Γ(c − b)) for Re(c − a − b) > 0 (DLMF 15.4.20).

## Related functions

[`hypergeom.hyper_poles`](hypergeom.hyper_poles.md) · [`hypergeom.hyper_laurent`](hypergeom.hyper_laurent.md)

## Guides

[Hypergeometric shifts, poles and limits](guide-hypergeometric-symbolic.md)
