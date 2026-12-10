# short_vectors

> `short_vectors(L, radius)`  
> the nonzero vectors v of the row lattice of L with |v| <= radius, one of each pair +-v, shortest first.
>
> `short_vectors(L, radius, max_count=k, max_nodes=N, coefficients=True)`  
> at most k of the shortest, at most N search nodes, and the coefficients c with v = c.L.
>
> `short_vectors(L, radius, pruning=p, trials=T, preprocess=beta, seed=s)`  
> pruned enumeration ("linear" or a list of coefficients), repeated on T re-randomized bases, each BKZ-reduced with block size beta first.

*Module:* `wolfsymb`

## Details

- Schnorr-Euchner enumeration (Math. Programming 66, 1994) after FLINT's LLL; the search runs in doubles (Gram-Schmidt from the exact Gram matrix, scaled by a power of two, so 2000-bit entries are fine) with a relative slack of 1e-9, and every vector and norm is checked exactly. With more than max_count candidates the radius shrinks to keep the shortest. max_nodes counts all trials together.
- Pruning (Gama-Nguyen-Regev, Eurocrypt 2010): pruning="linear" bounds the projected squared norm of the top d of k levels by d/k times radius^2; a list p_0..p_{L-1} (nondecreasing in (0, 1], last 1) uses p[ceil(d L / k) - 1]. A pruned search may miss vectors. trials=T repeats it on T re-randomized bases (a random unimodular transform, then LLL, or BKZ with block size preprocess; seed fixes the transforms) and merges the results, which is extreme pruning. Without pruning, trials and preprocess change only the cost, never the result.
- Cost: about 15 million nodes per second. On the 79-dimensional A3 lattice (BKZ-30 basis, nearly flat Gram-Schmidt profile) a complete search within the shortest basis vector needs about 2^31 nodes by the Gaussian heuristic; linear pruning took 279 s and found three vectors 3-7% shorter than the basis, all with t = 0. Flat profiles are the hardest case: in a 40-dimensional knapsack lattice linear pruning cut the search from 278000 nodes to 124.

## Examples

### Basic examples

```python
short_vectors([[1, 0, 3], [0, 1, 5]], 3)
```
```text
= [[1, -1, -2], [2, -1, 1]]
```

```python
short_vectors([[1, 0, 3], [0, 1, 5]], 4, max_count=2, max_nodes=10**6, coefficients=True)
```
```text
= ([[1, -1, -2], [2, -1, 1]], [[1, -1], [2, -1]])
```

### Pruning

```python
K = [[1, 0, 0, 0, 0, 1123], [0, 1, 0, 0, 0, 7219], [0, 0, 1, 0, 0, 3361], [0, 0, 0, 1, 0, 9001], [0, 0, 0, 0, 1, 4096]]
short_vectors(K, 3, pruning="linear", trials=4, preprocess=3, seed=1)
```
```text
= []
```

```python
short_vectors(K, 3, pruning=[0.25, 0.5, 1], trials=2)
```
```text
= []
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `max_count` |  | `1000` |  |
| `max_nodes` |  | `100000000` |  |
| `coefficients` |  | `False` | coefficients=True also returns the integer coefficients c with v = c.lattice. Pruning (Gama-Nguyen-Regev): pruning="linear" bounds the projected squared norm of the top d of k levels by d/k times the radius squared; a list p_0..p_{L-1} (nondecreasing, last 1) uses p[ceil(d L / k) - 1]. |
| `pruning` |  | `None` | Pruning (Gama-Nguyen-Regev): pruning="linear" bounds the projected squared norm of the top d of k levels by d/k times the radius squared; a list p_0..p_{L-1} (nondecreasing, last 1) uses p[ceil(d L / k) - 1]. |
| `trials` |  | `1` | A pruned search is far cheaper but may miss vectors; trials=N repeats it on N re-randomized bases (random unimodular transforms, then reduction; seed fixes them) and merges the results, which is extreme pruning. |
| `preprocess` |  | `None` | preprocess=beta BKZ-reduces each basis with block size beta first (LLL otherwise). |
| `seed` |  | `0` |  |

## Related functions

[`closest_vector`](closest_vector.md) · [`lattice_reduce`](lattice_reduce.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
