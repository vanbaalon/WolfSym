# lattice_reduce

> `lattice_reduce(matrix, transformation=False)`  
> FLINT LLL reduction of an integer row lattice.
>
> `B,U = lattice_reduce(A, transformation=True)`  
> returns B=U.A with an exact unimodular transformation.
>
> `lattice_reduce(A, method="textbook")`  
> exact LLL with delta 3/4; Mathematica's LatticeReduce (and the converter) use this basis.

*Module:* `wolfsymb`

## Details

- Requires 1..1024 rows, 1..4096 columns and at most 65536 bits per exact integer entry; the textbook method is exact rational arithmetic and slows as m^4, so a lattice of ~100 rows takes seconds to minutes. Dependent rows are allowed and may produce zero rows. With the default method the basis ordering/sign need not match Mathematica; method="textbook" (script `latticeReduce(A, "textbook")`, written by the converter for `LatticeReduce[A]`) runs the classical exact LLL with delta 3/4 (Cohen, Algorithm 2.6.3, ties rounded to even) and agreed with Mathematica 15 on 44 of 47 random lattices.
- Uses the installed FLINT fmpz_lll default context. The native adapter verifies B=U.A and det(U)=±1 exactly before returning. Tests independently verify Gram-Schmidt size reduction and the Lovasz inequality.
- A single foreign FLINT call is not cooperatively interruptible. Input limits bound the supported problem size; fixture workers additionally enforce wall/CPU/memory limits.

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

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `transformation` |  | `False` |  |
| `method` |  | `'flint'` | method="textbook": exact LLL with delta 3/4 (Cohen 2.6.3), the basis Mathematica's LatticeReduce gives in most cases; the default "flint" is FLINT's fmpz_lll (delta 0.99, a stronger reduction). At most 1024 rows, 4096 columns and 65536 bits per entry. |

## Related functions

[`matrix_det`](matrix_det.md) · [`matrix_dot`](matrix_dot.md) · [`relations.find_integer_relation`](relations.find_integer_relation.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
