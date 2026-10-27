# matrix_exp

> `matrix_exp(m, t=None)`  
> exp(m), or exp(t m), as an exact matrix.

*Module:* `wolfsymb`

## Details

- A rational matrix goes through the exact Jordan form; a real matrix with complex eigenvalues gives sin and cos. Irreducible characteristic factors of degree three and more give `rootSum(m, exp(t z) c(z, t), z)` entries. The script function `matrixExp` uses this path for rational matrices and the Putzer formula for matrices with parameters.

## Examples

### Basic examples

```python
matrix_exp([[0, 1], [-1, 0]], t)
```
```text
= [[cos(t), sin(t)], [-sin(t), cos(t)]]
```

```python
matrix_exp([[2, 1], [0, 2]], t)
```
```text
= [[exp(2 * t), t * exp(2 * t)], [0, exp(2 * t)]]
```

```python
matrix_exp([[1, 2], [3, 4]])
```
```text
= [[sqrt(33) * exp(5/2 - sqrt(33) / 2) / 22 - sqrt(33) * exp(sqrt(33) / 2 + 5/2) / 22 + exp(5/2 - sqrt(33) / 2) / 2 + exp(sqrt(33) / 2 + 5/2) / 2, -2 * sqrt(33) * (exp(-(sqrt(33) - 5) / 2) - exp((sqrt(33) + 5) / 2)) / 33], [-sqrt(33) * (exp(-(sqrt(33) - 5) / 2) - exp((sqrt(33) + 5) / 2)) / 11, sqrt(33) * exp(sqrt(33) / 2 + 5/2) / 22 - sqrt(33) * exp(5/2 - sqrt(33) / 2) / 22 + exp(5/2 - sqrt(33) / 2) / 2 + exp(sqrt(33) / 2 + 5/2) / 2]]
```

```ws
matrixExp({{1, 1}, {0, 1}})
```
```text
{{exp(1), exp(1)}, {0, exp(1)}}
```

### Scope

```python
matrix_exp([[0, 1, 0], [0, 0, 1], [2, 0, 0]], t)[0][0]
```
```text
= rootSum(wsLinsysZ^3 - 2, exp(t * wsLinsysZ) / 3, wsLinsysZ)
```

```python
matrix_exp([[1, -1], [1, 1]], t)
```
```text
= [[cos(t) * exp(t), -exp(t) * sin(t)], [exp(t) * sin(t), cos(t) * exp(t)]]
```

### Options

t: exp(t m); radicals=True: radical eigenvalues; rootsum_degree: smallest factor degree written as rootSum:


```python
matrix_exp([[0, 1], [-1, 0]], t=t)
```
```text
= [[cos(t), sin(t)], [-sin(t), cos(t)]]
```

```python
matrix_exp([[0, 1, 0], [0, 0, 1], [2, 0, 0]], t, radicals=True)[0][0]
```
```text
= 2 * cos(2^(1/3) * sqrt(3) * t / 2) * exp(-2^(1/3) * t / 2) / 3 + exp(2^(1/3) * t) / 3
```

```python
matrix_exp([[0, 1, 0], [0, 0, 1], [2, 0, 0]], t, rootsum_degree=4)[0][0]
```
```text
= exp(t * root(x^3 - 2, 1)) / 3 + exp(t * root(x^3 - 2, 2)) / 3 + exp(t * root(x^3 - 2, 3)) / 3
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `t` |  | `None` |  |
| `radicals` | bool | `False` |  |
| `rootsum_degree` | int | `3` |  |

## Returns

a matrix (list of rows) of expressions

## Errors

- `E_UNSUPPORTED_DOMAIN`: the system is nonlinear, has coefficients depending on the variable, is not square, or its highest derivatives cannot be solved for
- `E_USAGE`: the matrix is not square

## Algorithms and credits

- Per irreducible factor m of the characteristic polynomial the generalised eigenspaces are computed over the
  number field K = Q[z]/(m) (Jordan chains and the dual rows from the left generalised eigenvectors), never over a
  splitting field. The structure follows M. Giesbrecht, *Nearly optimal algorithms for canonical matrix forms*,
  SIAM J. Comput. 24 (1995), [doi:10.1137/S0097539793252577](https://doi.org/10.1137/S0097539793252577), and
  A. Storjohann, *An O(n^3) algorithm for the Frobenius normal form*, ISSAC 1998,
  [doi:10.1145/281508.281570](https://doi.org/10.1145/281508.281570). The characteristic polynomial is factored with FLINT.
- The result is checked exactly: sum over the factors of Tr_(K/Q)(P J Q) = A and of Tr_(K/Q)(P Q) = I.
- exp(tA) is assembled block by block from the Jordan decomposition (the minimal-polynomial / Hermite
  interpolation formula e^{tA} = sum p_k(t) A^k restricted to each generalised eigenspace). E. J. Putzer,
  *Avoiding the Jordan canonical form in the discussion of linear systems with constant coefficients*, Amer. Math.
  Monthly 73 (1966), is used by `matrixExp` for matrices with parameters. For irreducible factors of degree 3 and
  more the contribution of the roots is one `rootSum` over the factor, which keeps the output size polynomial.
  C. Moler, C. Van Loan, *Nineteen dubious ways to compute the exponential of a matrix, twenty-five years
  later*, SIAM Rev. 45 (2003), [doi:10.1137/S00361445024180](https://doi.org/10.1137/S00361445024180), is the
  reference for what not to do numerically; the exact route has no scaling-and-squaring issue.
- A system with forcing is solved by variation of constants, z(t) = exp(tA) (C + integral of exp(-sA) b(s) ds).

## Related functions

[`jordan_form`](jordan_form.md) · [`dsolve`](dsolve.md)

## Guides

[Recurrences and generating functions](guide-recurrences.md)
