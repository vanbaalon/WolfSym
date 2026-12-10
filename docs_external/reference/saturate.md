# saturate

> `saturate(A)`  
> a Z-basis (Hermite form) of span_Q(rows of A) intersected with Z^n, for a rational matrix A.

*Module:* `wolfsymb`

## Details

- The integer points of a rational subspace. RREF R of A over Q (Gauss-Jordan, fast when A is already close to RREF); with D the common denominator of R's non-pivot columns the integer points are u.R with u in Z^rank and u.(D R) = 0 mod D, a congruence kernel solved by one Howell form modulo D. Any rank; no factorisation of D or of the index, no LLL.
- PARI's matrixqz(A, -2) and Magma's Saturation compute the same lattice by p-saturation, which needs the primes of the index. On the A3 bootstrap system (79 x 389, D of 1340 bits with a 1208-bit factor besides 2, 3, 5) saturate takes 5 s; Mathematica took 423 s by HNF of the dual and 952 s by LLL of the 390 x 390 embedding, for the same lattice.
- The result is in Hermite normal form, so equal results mean equal lattices; reduce it with lattice_reduce.

## Examples

### Basic examples

```python
saturate([[2, 4, 6]])
```
```text
= [[1, 2, 3]]
```

```python
saturate([[1, 1, 1], [3, 5, 7]])
```
```text
= [[1, 0, -1], [0, 1, 2]]
```

```python
from fractions import Fraction as F
saturate([[F(1, 2), 1, 0], [0, F(1, 3), F(2, 3)]])
```
```text
= [[1, 0, -4], [0, 1, 2]]
```

## Related functions

[`congruence_kernel`](congruence_kernel.md) · [`affine_integer_points`](affine_integer_points.md) · [`hermite_normal_form`](hermite_normal_form.md) · [`lattice_reduce`](lattice_reduce.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
