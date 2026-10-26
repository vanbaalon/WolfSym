# hypergeom.hyper_transform

> `hypergeom.hyper_transform(F, to='1-z')`  
> 2F1 rewritten by an edge of the transformation graph: 'euler', 'pfaff', '1-z', '1/z', '1/(1-z)', '1-1/z', with Gamma coefficients and principal branch factors.

*Module:* `wolfsymb.hypergeom`

## Details

- Resonant parameters (c − a − b or a − b an integer) go to the combined limit (hyper_parameter_limit), never to Γ(0); without it ResonanceNeedsLimit.
- On the cut z > 1 the principal powers give the limit from below (Mathematica's convention).

## Examples

### Basic examples

```python
a, b, c = rational(1, 3), rational(-2, 7), rational(5, 4)
hyper_transform(hypergeometric2F1(a, b, c, z), '1/z')
```
```text
= Gamma(13/21) * Gamma(5/4) * hypergeometric2F1(-2/7, -15/28, 8/21, 1 / z) * (-z)^(2/7) / (Gamma(1/3) * Gamma(43/28)) + Gamma(-13/21) * Gamma(5/4) * hypergeometric2F1(1/3, 1/12, 34/21, 1 / z) / (Gamma(-2/7) * Gamma(11/12) * (-z)^(1/3))
```

```python
hyper_transform(hypergeometric2F1(a, b, c, z), to='pfaff')
```
```text
= hypergeometric2F1(1/3, 43/28, 5/4, z / (z - 1)) / (1 - z)^(1/3)
```

### Properties and relations

```python
from wolfsymb.hypergeom.transform import TRANSFORMATIONS, hyper_2f1_transform_eval
TRANSFORMATIONS['1-z'].branch_action(rational(1, 3), rational(-2, 7), rational(5, 4))
```
```text
= [1, exp(101/42 * I * pi)]
```

```python
v, rep = hyper_2f1_transform_eval(rational(1, 3), rational(-2, 7), rational(5, 4), rational(11, 10), 20)
print(rep.explain())
```
```text
chosen: 1-1/z (|w| = 0.0909)
  identity |w|=1.1 terms~0 lost~0.0 digits cost~inf no fast convergence
  euler    |w|=1.1 terms~0 lost~0.0 digits cost~inf no fast convergence
  pfaff    |w|=11 terms~0 lost~0.0 digits cost~inf no fast convergence
  1-z      |w|=0.1 terms~21 lost~0.0 digits cost~42 
  1/z      |w|=0.909 terms~484 lost~0.2 digits cost~980 
  1/(1-z)  |w|=10 terms~0 lost~0.0 digits cost~inf no fast convergence
  1-1/z    |w|=0.0909 terms~20 lost~0.0 digits cost~40 
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `to` | str | `'1-z'` | F = 2F1(a, b; c; z) rewritten by the edge ``to`` ("euler", "pfaff", "1-z", "1/z", "1/(1-z)", "1-1/z") as a sum of 2F1 heads with Gamma coefficients and principal branch factors. |

## Errors

- `E_RESONANCE`: a resonant edge without a combined limit

## Related functions

[`hypergeom.hyper_transformations`](hypergeom.hyper_transformations.md) · [`hypergeom.hyper_parameter_limit`](hypergeom.hyper_parameter_limit.md)

## Guides

[Hypergeometric continuation, monodromy and asymptotics](guide-hypergeometric-continuation.md)
