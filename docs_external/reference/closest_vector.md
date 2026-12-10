# closest_vector

> `closest_vector(L, target)`  
> (v, |v - target|^2) for a lattice vector v closest to the rational target.
>
> `closest_vector(L, target, radius=r, max_nodes=N, coefficients=True)`  
> only within distance r (None if no lattice vector is that close), at most N nodes, with the coefficients of v.
>
> `closest_vector(L, target, pruning=p, trials=T, preprocess=beta, seed=s)`  
> pruned enumeration as in short_vectors: the closest vector found, at least as close as Babai's point.

*Module:* `wolfsymb`

## Details

- Schnorr-Euchner enumeration around the target after LLL. Without a radius the search starts from Babai's nearest-plane point, so the result is a true closest vector; the cost is exponential in the dimension in the worst case. The Gram-Schmidt data here are exact rationals (the target's distance from the span needs them), so each trial costs a few seconds in dimension 80.
- With pruning the result is the closest vector found; Babai's point is always a candidate, so without a radius something is always returned.
- The affine problem 'x = x0 + sum z_k B_k with small entries' is closest_vector(B, -x0) (x = v + x0) when the vectors are weighted suitably; the Kannan embedding only approximates it.

## Examples

### Basic examples

```python
closest_vector([[1, 0, 3], [0, 1, 5]], [1, 1, 1])
```
```text
= ([0, 0, 0], 3)
```

```python
from fractions import Fraction as F
closest_vector([[2, 0], [1, 3]], [F(7, 2), F(5, 2)], radius=2, max_nodes=10**6, coefficients=True)
```
```text
= ([3, 3], 1/2, [1, 1])
```

```python
closest_vector([[1, 0, 3], [0, 1, 5]], [1, 1, 1], pruning="linear", trials=2, preprocess=2, seed=3)
```
```text
= ([0, 0, 0], 3)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `radius` |  | `None` |  |
| `max_nodes` |  | `100000000` |  |
| `coefficients` |  | `False` | coefficients=True adds c with v = c.lattice. |
| `pruning` |  | `None` |  |
| `trials` |  | `1` |  |
| `preprocess` |  | `None` |  |
| `seed` |  | `0` |  |

## Related functions

[`short_vectors`](short_vectors.md) · [`lattice_reduce`](lattice_reduce.md) · [`affine_integer_points`](affine_integer_points.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
