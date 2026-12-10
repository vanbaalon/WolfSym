# affine_integer_points

> `affine_integer_points(B, x0)`  
> the integer points x = t x0 + sum z_k B_k (t, z_k integers) of an affine family, saturated and LLL-reduced.
>
> `affine_integer_points(B, x0, weights=w, t_weight=s, method=m, delta=d, eta=e)`  
> with coordinate weights, a weight for t and LLL parameters.

*Module:* `wolfsymb`

## Details

- Returns a dict: basis (saturate of [B | 0; x0 | 1], whose last coordinate is t), reduced (its LLL basis; rows end with t), coefficients (z_1, ..., z_r, t of each reduced vector) and candidates (the reduced vectors with t != 0, as (x, t, factor_integer(|t|))).
- The two-stage LLL of the A3 bootstrap: on Bm (78 x 389) and xp it takes about 18 s (5 s saturation, 12 s LLL from the Hermite basis), gives the same lattice as Mathematica's two stages (equal HNF) and the one vector with t != 0, |t| = 2^43 3^5 5^4. Mathematica: 952 s + 3 s.
- t is an integer here, as in the Mathematica run; points with rational t are the saturation of span(B, x0), saturate(B + [x0]).

## Examples

### Basic examples

```python
from fractions import Fraction as F
r = affine_integer_points([[0, F(1, 3), F(1, 3)]], [F(1, 2), F(1, 2), 0])
r["reduced"], r["candidates"]
```
```text
= ([[0, 1, 1, 0], [1, 0, -1, 2]], [([1, 0, -1], 2, [(2, 1)])])
```

```python
from fractions import Fraction as F
r = affine_integer_points([[0, F(1, 3), F(1, 3)]], [F(1, 2), F(1, 2), 0], weights=[1, 1, 10], t_weight=2, method="flint", delta=0.99, eta=0.51)
r["reduced"]
```
```text
= [[1, 1, 0, 2], [0, -1, -1, 0]]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `weights` |  | `None` |  |
| `t_weight` |  | `1` |  |
| `method` |  | `'flint'` |  |
| `delta` |  | `None` |  |
| `eta` |  | `None` |  |

## Related functions

[`saturate`](saturate.md) · [`lattice_reduce`](lattice_reduce.md) · [`closest_vector`](closest_vector.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
