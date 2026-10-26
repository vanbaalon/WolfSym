# coefficient_arrays

> `coefficient_arrays(polynomials, variables)`  
> sparse coefficient tensors ordered by total polynomial degree.

*Module:* `wolfsymb`

## Details

- variables must be distinct explicit symbols. Coefficients may be symbolic expressions independent of these variables. Equations contribute lhs-rhs; negative or nonpolynomial variable powers reject. Maximum total degree is 30.
- For m polynomials in n variables, degree d has shape (m,n,...,n), with d variable axes. Each monomial occupies the slot with variable indices in nondecreasing order, matching Mathematica's default unsymmetrized convention.
- Contract the last d axes with the variable vector to recover the degree-d part. A scalar polynomial omits the equation axis and returns a scalar constant term. Symmetric and pattern-variable options are unsupported.

## Examples

### Basic examples

```python
ca = coefficient_arrays([a+x+2*y, x*y+y**3], [x,y])
[t.normal() for t in ca]
```
```text
= [[a, 0], [[1, 2], [0, 0]], [[[0, 0], [0, 0]], [[0, 1], [0, 0]]], [[[[0, 0], [0, 0]], [[0, 0], [0, 0]]], [[[0, 0], [0, 0]], [[0, 0], [0, 1]]]]]
```

```ws
normal(coefficientArrays({a+x+2*y,x*y+y^3}, {x,y}))
```
```text
{{a, 0}, {{1, 2}, {0, 0}}, {{{0, 0}, {0, 0}}, {{0, 1}, {0, 0}}}, {{{{0, 0}, {0, 0}}, {{0, 0}, {0, 0}}}, {{{0, 0}, {0, 0}}, {{0, 0}, {0, 1}}}}}
```

### Applications

```python
c,A = coefficient_arrays([2*x+y-1,x+2*y], [x,y])
linear_solve(A,-c).normal()
```
```text
= [2/3, -1/3]
```

## Related functions

[`SparseArray`](SparseArray.md) · [`linear_solve`](linear_solve.md) · [`matrix_dot`](matrix_dot.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
