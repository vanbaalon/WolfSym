# congruence_kernel

> `congruence_kernel(A, m)`  
> a Z-basis (Hermite form) of { z in Z^r : z.A = 0 mod m } for an r x c integer matrix A.

*Module:* `wolfsymb`

## Details

- The Howell form of [A | I] over Z/m gives generators of the kernel modulo m; m Z^r is added and the basis put in Hermite form. m may have any size and need not be factored.
- The integer combinations u with u.G integral for a rational G with denominator m: congruence_kernel(m G, m).

## Examples

### Basic examples

```python
congruence_kernel([[3], [5], [7]], 12)
```
```text
= [[1, 0, 3], [0, 1, 1], [0, 0, 12]]
```

```python
congruence_kernel([[1, 2], [3, 4]], 10)
```
```text
= [[5, 5], [0, 10]]
```

## Related functions

[`howell_form`](howell_form.md) · [`saturate`](saturate.md) · [`integer_kernel`](integer_kernel.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
