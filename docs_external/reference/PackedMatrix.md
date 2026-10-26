# PackedMatrix

> `packed_matrix(rows)`  
> copies an exact rational matrix into immutable reusable native storage.
>
> `PackedMatrix(rows)`  
> the equivalent constructor.
>
> `matrix_dot(a, b); a @ b`  
> returns a packed product when either operand is packed.
>
> `normal(a); a.normal(max_elements=1100000)`  
> materializes nested Expr lists explicitly.

*Module:* `wolfsymb`

## Details

- Nonempty rectangular rank-two rational matrices only; floats, booleans, Gaussian and symbolic entries reject. A copy is taken, so later source edits cannot change the matrix. Operands must share a characteristic-zero context.
- shape and backend are read-only. Packed matrices support dot and @, including chains; normal(result) or result.normal() materializes ordinary expressions; indexing materializes only the selected entry or row. By default, dense rational rank-two products with at least 256 output entries return PackedMatrix, including when inputs are lists. Smaller results remain lists. compact=False forces lists; compact=True requests compact storage at any size.
- On macOS, bounded integer products use Accelerate GEMM only when k*maxAbs(A)*maxAbs(B) <= 2^52, making integer products and partial sums exactly representable. This is exact integer arithmetic in binary64 storage, not approximate conversion of rational inputs.
- Larger integer products can use up to eight fixed 16-bit primes, cached residue planes and deterministic CRT. Both operand bit lengths must be <=60 and the conservative signed output bound <=120 bits. Small shapes and other rational products retain FLINT. On platforms without Accelerate, packed products use FLINT.
- Packing, first residue conversion and normal have costs. Performance wins concern resident products; converting to Expr lists after every operation forfeits most of the benefit. There is no result memoization and no GPU dispatch.
- The same 1100000-list-slot and 1100000000 multiply-add bounds apply as for native dense products. Cached residue planes are private and initialized once with thread synchronization.

## Examples

### Basic examples

```python
p = packed_matrix(A)
q = matrix_dot(p,p)
q.normal()
q.shape
```
```text
= (2, 2)
```

```ws
p := packedMatrix({{2,1},{1,2}})
normal(dot(p,p))
dimensions(p)
```
```text
{{5, 4}, {4, 5}}
{2, 2}
```

## Errors

- `E_UNSUPPORTED_DOMAIN`: unsupported shape/domain, mismatched context/dimensions or allocation budget

## Related functions

[`matrix_dot`](matrix_dot.md) · [`SparseArray`](SparseArray.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
