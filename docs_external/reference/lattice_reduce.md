# lattice_reduce

> `lattice_reduce(matrix, transformation=False)`  
> FLINT LLL reduction of an integer row lattice.
>
> `B,U = lattice_reduce(A, transformation=True)`  
> returns B=U.A with an exact unimodular transformation.
>
> `lattice_reduce(A, method="textbook")`  
> exact LLL with delta 3/4; Mathematica's LatticeReduce (and the converter) use this basis.
>
> `lattice_reduce(A, delta=d, eta=e, column_weights=w, removal_bound=b)`  
> FLINT's LLL with parameters: coordinate j weighted by w_j while reducing (vectors returned unweighted), and only the leading vectors of Gram-Schmidt norm at most b kept.
>
> `lattice_reduce(A, bkz=beta, bkz_tours=t, bkz_max_nodes=N)`  
> BKZ with block size beta after LLL: shorter vectors than LLL, at a cost exponential in beta.
>
> `lattice_reduce(A, bkz=beta, bkz_pruning=p)`  
> BKZ with pruned block searches: "auto" (linear from beta = 30), "none", "linear" or coefficients.

*Module:* `wolfsymb`

## Details

- Requires 1..1024 rows, 1..4096 columns and at most 65536 bits per exact integer entry; the textbook method is Cohen's integral LLL (Algorithm 2.6.7, exact integers throughout): on integer-relation lattices about 0.5 s at 79 rows and 15-30 s at 150-250 rows, roughly 2-3 times the default method. Dependent rows are allowed and may produce zero rows. With the default method the basis ordering/sign need not match Mathematica; method="textbook" (script `latticeReduce(A, "textbook")`, written by the converter for `LatticeReduce[A]`) runs the classical exact LLL with delta 3/4 (Cohen, Algorithm 2.6.3, ties rounded to even) and agreed with Mathematica 15 on 44 of 47 random lattices (FLINT's exact classical and Storjohann LLL: 43; FLINT's L2 at delta 3/4: 34). Mathematica now uses a floating-point L2 (Nguyen-Stehle) implementation, so exact agreement in every case is not expected.
- Uses the installed FLINT fmpz_lll default context. The native adapter verifies B=U.A and det(U)=±1 exactly before returning. Tests independently verify Gram-Schmidt size reduction and the Lovasz inequality.
- A single foreign FLINT call is not cooperatively interruptible. Input limits bound the supported problem size; fixture workers additionally enforce wall/CPU/memory limits.
- bkz=beta: BKZ (Schnorr-Euchner) on top of FLINT's LLL. Each tour visits the blocks of beta consecutive vectors; a shortest vector of the block's projected lattice is found by Schnorr-Euchner enumeration (doubles, from an exact Gram matrix), and when it is shorter than sqrt(delta) times the block's first Gram-Schmidt vector (delta default 0.99) it is inserted by unimodular gcd row operations followed by LLL. Tours run until one changes nothing, or bkz_tours of them; a block search past bkz_max_nodes nodes (default 10^6) keeps its best vector so far. B = U.A is checked exactly. With beta equal to the dimension the first vector is a shortest vector. column_weights combine with bkz; removal_bound and eta do not. bkz_pruning="auto" prunes the block searches linearly from block size 30 on (as BKZ 2.0 does, without its recursive preprocessing); pruned blocks may keep a slightly longer vector. With delta < 1, the first vector of a full-block BKZ is shortest only up to the factor 1/delta in squared norm. fplll (through fpylll) remains faster for large blocks.

## Examples

### Basic examples

```python
B,U = lattice_reduce([[1,1,1],[-1,0,2],[3,5,6]], transformation=True)
B,U
```
```text
= ([[0, 1, 0], [1, 0, 1], [-1, 0, 2]], [[-4, -1, 1], [5, 1, -1], [0, 1, 0]])
```

```python
lattice_reduce([[1,0,3],[0,1,5]], method="textbook")
```
```text
= [[-2, 1, -1], [-1, 1, 2]]
```

```ws
latticeReduce({{1,1},{1,-1}})
latticeReduce({{1,0,3},{0,1,5}}, "textbook")
```
```text
{{1, 1}, {1, -1}}
{{-2, 1, -1}, {-1, 1, 2}}
```

### Options

```python
L = [[1, 0, 0, 1000], [0, 1, 0, 1717], [0, 0, 1, 2223]]
lattice_reduce(L, column_weights=[1, 1, 1, 10**6])
```
```text
= [[-9, -9, 11, 0], [-134, 113, -27, 0], [61, -42, 5, 1]]
```

```python
lattice_reduce(L, column_weights=[1, 1, 1, 10**6], removal_bound=100)
```
```text
= [[-9, -9, 11, 0]]
```

```python
lattice_reduce(L, delta=0.75, eta=0.51)
```
```text
= [[1, 2, -2, -12], [11, -9, 2, -7], [-9, -9, 11, 0]]
```

```python
K = [[1, 0, 0, 0, 0, 1123], [0, 1, 0, 0, 0, 7219], [0, 0, 1, 0, 0, 3361], [0, 0, 0, 1, 0, 9001], [0, 0, 0, 0, 1, 4096]]
lattice_reduce(K, bkz=5, bkz_tours=4, bkz_max_nodes=10**5)
```
```text
= [[1, 1, -2, -2, 4, 2], [2, 1, 4, -3, 1, 2], [-2, 1, -1, -2, 4, -6], [5, 3, -3, -1, -2, -4], [-6, 3, -2, 0, -2, 5]]
```

```python
lattice_reduce(K, bkz=5, bkz_pruning="linear")
```
```text
= [[1, 1, -2, -2, 4, 2], [2, 1, 4, -3, 1, 2], [-2, 1, -1, -2, 4, -6], [5, 3, -3, -1, -2, -4], [-6, 3, -2, 0, -2, 5]]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `transformation` |  | `False` |  |
| `method` |  | `'flint'` | method="textbook": exact LLL with delta 3/4 (Cohen 2.6.3), the basis Mathematica's LatticeReduce gives in most cases; the default "flint" is FLINT's fmpz_lll (delta 0.99, a stronger reduction). With delta, eta (FLINT defaults 0.99, 0.51), column_weights (positive rationals w_j: coordinate j is multiplied by w_j while reducing, and the returned vectors are unscaled, i.e. |
| `delta` |  | `None` |  |
| `eta` |  | `None` |  |
| `column_weights` |  | `None` |  |
| `removal_bound` |  | `None` |  |
| `bkz` |  | `None` | bkz=beta (block size, at least 2) runs BKZ after LLL: tours over blocks of beta consecutive vectors, each replacing the block's first Gram-Schmidt vector by a shortest vector of the projected block (Schnorr-Euchner enumeration) when that is shorter by the factor sqrt(delta) (default 0.99), until a tour changes nothing or after bkz_tours tours. |
| `bkz_tours` |  | `None` |  |
| `bkz_max_nodes` |  | `1000000` |  |
| `bkz_pruning` |  | `'auto'` |  |

## Related functions

[`matrix_det`](matrix_det.md) · [`matrix_dot`](matrix_dot.md) · [`relations.find_integer_relation`](relations.find_integer_relation.md) · [`saturate`](saturate.md) · [`short_vectors`](short_vectors.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
