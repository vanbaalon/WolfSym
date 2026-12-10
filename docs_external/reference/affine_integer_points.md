# affine_integer_points

> `affine_integer_points(B, x0)`  
> the integer points x = t x0 + sum z_k B_k (t, z_k integers) of an affine family, saturated and LLL-reduced.
>
> `affine_integer_points(B, x0, weights=w, t_weight=s, method=m, delta=d, eta=e)`  
> with coordinate weights, a weight for t and LLL parameters.
>
> `affine_integer_points(B, x0, bkz=beta)`  
> BKZ with block size beta instead of LLL for the reduction.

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

```python
from fractions import Fraction as F
affine_integer_points([[0, F(1, 3), F(1, 3)]], [F(1, 2), F(1, 2), 0], bkz=2)["reduced"]
```
```text
= [[0, 1, 1, 0], [1, 0, -1, 2]]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `weights` |  | `None` |  |
| `t_weight` |  | `1` |  |
| `method` |  | `'flint'` |  |
| `delta` |  | `None` |  |
| `eta` |  | `None` |  |
| `bkz` |  | `None` | Returns a dict: - "basis": a Z-basis (Hermite form) of the lattice of (x, t) with x integral, x in span(B, x0) and t an integer (saturate of [B \| 0; x0 \| 1]); - "reduced": its LLL-reduced basis, with coordinates multiplied by weights (one per coordinate of x) and t by t_weight while reducing, returned unscaled; the last entry of each row is t (bkz=beta: BKZ with that block size instead of LLL, see lattice_reduce); - "coefficients": for each reduced vector, its rational coefficients (z_1, ..., z_r, t) on the generators; - "candidates": the reduced vectors with t != 0, as (x, t, factor_integer(\|t\|)). This is the two-stage LLL of the A3 bootstrap (saturation, then reduction) without the large embedding. |

## Related functions

[`saturate`](saturate.md) · [`lattice_reduce`](lattice_reduce.md) · [`closest_vector`](closest_vector.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
