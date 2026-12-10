# short_vectors

> `short_vectors(L, radius)`  
> the nonzero vectors v of the row lattice of L with |v| <= radius, one of each pair +-v, shortest first.
>
> `short_vectors(L, radius, max_count=k, max_nodes=N, coefficients=True)`  
> at most k of the shortest, at most N search nodes, and the coefficients c with v = c.L.

*Module:* `wolfsymb`

## Details

- Schnorr-Euchner enumeration (Math. Programming 66, 1994) after FLINT's LLL; floating-point pruning with a relative slack of 1e-9, every vector and norm checked exactly. With more than max_count candidates the radius shrinks to keep the shortest.
- The cost grows exponentially with the dimension: about 15 million nodes per second; a full shortest-vector search in the 79-dimensional A3 lattice exceeds 2e8 nodes. There is no BKZ preprocessing or pruning yet, so use it in moderate dimension or with a tight radius.

## Examples

### Basic examples

```python
short_vectors([[1, 0, 3], [0, 1, 5]], 3)
```
```text
= [[-1, 1, 2], [2, -1, 1]]
```

```python
short_vectors([[1, 0, 3], [0, 1, 5]], 4, max_count=2, max_nodes=10**6, coefficients=True)
```
```text
= ([[-1, 1, 2], [2, -1, 1]], [[-1, 1], [2, -1]])
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `max_count` |  | `1000` |  |
| `max_nodes` |  | `100000000` |  |
| `coefficients` |  | `False` | coefficients=True also returns the integer coefficients c with v = c.lattice. |

## Related functions

[`closest_vector`](closest_vector.md) · [`lattice_reduce`](lattice_reduce.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
