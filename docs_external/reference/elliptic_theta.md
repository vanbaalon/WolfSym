# elliptic_theta

> `elliptic_theta(j,z,q=None)`  
> Jacobi theta_j(z,q); the two-argument form sets z=0.

*Module:* `wolfsymb`

## Details

- j is an exact integer 1..4; |q|<1. Classical argument z, nome q=exp(i*pi*tau). The Arb adapter uses z/pi and Log(q)/(i*pi). Theta 1/2 use principal q^(1/4).
- z derivatives through order 64 evaluate with certified theta jets. The first q derivative is -theta_zz/(4*q); higher q derivatives may remain formal. The index is discrete.
- Series in q about zero are Fourier/Puiseux expansions; Taylor series in z are supported. Simultaneous z and q expansions are rejected. No continuation outside the unit nome disk.

## Examples

### Basic examples

```ws
ellipticTheta(3,0,1/5)
```
```text
ellipticTheta(3, 0, 1/5)
```

```python
elliptic_theta(3,0), elliptic_theta(2,0)
```
```text
= (1, 0)
```

```python
series(elliptic_theta(2,z,x),x,0,3)
```
```text
= 2 * x^(1/4) * cos(z) + 2 * x^(9/4) * cos(3 * z) + O(x^(13/4))
```

```python
evaluate(elliptic_theta(3,rational(1,3),rational(999,1000)),backend="arb",digits=50)
```
```text
= 3.2934826371892248010719249427955765565570032619295e-47
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `q` |  | `None` |  |

## Errors

- `E_DOMAIN`: outside the documented domain or degree/index bounds

## Algorithms and credits

Native Arb/FLINT evaluation. Operation support and benchmark evidence: [Stage 4 report](../development/physics-stage4-report.md).

## Related functions

[`evaluate`](evaluate.md) · [`series`](series.md) · [`diff`](diff.md) · [`function_expand`](function_expand.md)

## Guides

[Physics special functions](guide-physics-special-functions.md)
