# hurwitz_zeta

> `hurwitz_zeta(s,a)`  
> Shifted zeta with Mathematica argument order.

*Module:* `wolfsymb`

## Details

- Principal branch in a. A simple pole at s=1. Nonpositive integer shifts are excluded from the supported numeric contract, except polynomial reductions for integer -32<=s<=0.
- d/da=-s*zeta(s+1,a); d/ds remains a formal derivative. Laurent series at s=1 use generalized Stieltjes constants. Taylor series in regular shifts use exact derivatives.
- function_expand reduces positive integer shifts <=128 and positive integer orders <=32; even-order constants reuse native Bernoulli values.

## Examples

### Basic examples

```ws
functionExpand(hurwitzZeta(2,3))
```
```text
pi^2 / 6 - 5/4
```

```python
function_expand(hurwitz_zeta(2,3))
```
```text
= pi^2 / 6 - 5/4
```

```python
series(hurwitz_zeta(1+x,3),x,0,2)
```
```text
= 1 / x - polygamma(0, 3) - x * stieltjesGamma(1, 3) + x^2 * stieltjesGamma(2, 3) / 2 + O(x^3)
```

```python
diff(hurwitz_zeta(2,z),z)
```
```text
= -2 * hurwitzZeta(3, z)
```

## Errors

- `E_DOMAIN`: outside the documented domain or degree/index bounds

## Algorithms and credits

Native Arb/FLINT evaluation. Operation support and benchmark evidence: [Stage 4 report](../development/physics-stage4-report.md).

## Related functions

[`evaluate`](evaluate.md) · [`series`](series.md) · [`diff`](diff.md) · [`function_expand`](function_expand.md)

## Guides

[Physics special functions](guide-physics-special-functions.md)
