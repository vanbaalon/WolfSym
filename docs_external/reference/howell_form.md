# howell_form

> `howell_form(A, m)`  
> the Howell form of the integer matrix A over Z/m (its nonzero rows).

*Module:* `wolfsymb`

## Details

- The row echelon form over Z/m (J. A. Howell, 1986): the row span over Z/m is A's, and for every j the rows vanishing in the first j columns span everything in the row span that vanishes there. Unique, so it decides equality of submodules of (Z/m)^n. FLINT fmpz_mat_howell_form_mod; m of any size.

## Examples

### Basic examples

```python
howell_form([[4, 6], [2, 3]], 12)
```
```text
= [[2, 3], [0, 6]]
```

```python
howell_form([[2, 4], [3, 6], [1, 1]], 6)
```
```text
= [[1, 0], [0, 1]]
```

## Related functions

[`congruence_kernel`](congruence_kernel.md) · [`hermite_normal_form`](hermite_normal_form.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
