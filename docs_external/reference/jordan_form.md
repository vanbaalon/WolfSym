# jordan_form

> `jordan_form(m)`  
> (P, J) with m = P J P^-1 exactly, J in Jordan normal form.

*Module:* `wolfsymb`

## Details

- Eigenvalues are rationals, radicals for degree two and `root` objects for irreducible characteristic factors of degree three and more (the roots in `root` order). Blocks are ordered by factor degree and root order, and by decreasing size inside an eigenvalue. Matrices with symbolic entries use the same algorithm over expressions, with eigenvalues from linear and quadratic factors.
- The script form `jordanForm(m)` returns `{P, J}`.

## Examples

### Basic examples

```python
jordan_form([[2, 1], [-1, 0]])
```
```text
= ([[1, 1], [-1, 0]], [[1, 1], [0, 1]])
```

```python
jordan_form([[0, 1], [-1, 0]])
```
```text
= ([[I, -I], [1, 1]], [[-I, 0], [0, I]])
```

```ws
jordanForm({{1, 2}, {3, 4}})
```
```text
{{{-sqrt(33) / 6 - 1/2, sqrt(33) / 6 - 1/2}, {1, 1}}, {{5/2 - sqrt(33) / 2, 0}, {0, sqrt(33) / 2 + 5/2}}}
```

### Options

radicals=True: cubic and quartic eigenvalues as radicals instead of root objects:


```python
jordan_form([[0, 1, 0], [0, 0, 1], [2, 0, 0]], radicals=True)[1]
```
```text
= [[2^(1/3), 0, 0], [0, 2^(1/3) * (-1/2 * I * sqrt(3) - 1/2), 0], [0, 0, 2^(1/3) * (1/2 * I * sqrt(3) - 1/2)]]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `radicals` | bool | `False` | Eigenvalues are rationals, radicals for degree two, ``root`` objects for irreducible characteristic factors of degree >= 3 (Cardano/Ferrari radicals with ``radicals=True``). |

## Returns

a pair of matrices (lists of rows)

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

[`matrix_exp`](matrix_exp.md) · [`dsolve`](dsolve.md) · [`roots`](roots.md)

## Guides

[Recurrences and generating functions](guide-recurrences.md)
