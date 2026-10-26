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
| `values` |  | `None` | the parameter point {parameter: value} |
| `constraint` |  | `None` | the resonant combination (c - a - b for z = 1, b - a for z = oo) that tends to `value` |
| `value` |  | `None` | the integer value m of `constraint` at the resonance |
| `at` |  | `None` | 1 or oo: the singular point of 2F1 whose connection formula is expanded at the resonance |
| `order` | int | `0` | number of higher coefficients in delta of the resonant limit (default 0: the limit only) |
| `approach` | str | `'analytic'` | how the limit is taken; only 'analytic' (along the parameter, the function analytic in it) is implemented |
| `branch` | str | `'principal'` | the branch of the result; only 'principal' is implemented |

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
