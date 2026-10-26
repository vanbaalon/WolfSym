# lattice_reduce

> `lattice_reduce(matrix, transformation=False)`  
> FLINT LLL reduction of an integer row lattice.
>
> `B,U = lattice_reduce(A, transformation=True)`  
> returns B=U.A with an exact unimodular transformation.

*Module:* `wolfsymb`

## Details

- Requires 1..64 rows, 1..128 columns and at most 4096 bits per exact integer entry. Dependent rows are allowed and may produce zero rows. Output basis ordering/sign need not match Mathematica.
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

```ws
latticeReduce({{1,1},{1,-1}})
```
```text
{{1, 1}, {1, -1}}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `transformation` |  | `False` |  |

## Related functions

[`matrix_det`](matrix_det.md) · [`matrix_dot`](matrix_dot.md) · [`relations.find_integer_relation`](relations.find_integer_relation.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
