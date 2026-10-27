"""Reference sources: constant-coefficient linear systems, Jordan form and the matrix exponential (core plan C7b)."""
from build_reference import entry

G = ["recurrences"]
SETUP = "t = symbol('t')\n"

CREDITS = """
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
"""

ERR = {"E_UNSUPPORTED_DOMAIN": "the system is nonlinear, has coefficients depending on the variable, is not square, or its highest derivatives cannot be solved for",
       "E_USAGE": "the matrix is not square"}

ENTRIES = [
    entry("jordan_form", [("jordan_form(m)", "(P, J) with m = P J P^-1 exactly, J in Jordan normal form.")],
          setup=SETUP, guides=G, aliases=["jordanForm", "JordanDecomposition"], errors=ERR, algorithms=CREDITS,
          returns="a pair of matrices (lists of rows)",
          details=["Eigenvalues are rationals, radicals for degree two and `root` objects for irreducible characteristic factors of degree three and more (the roots in `root` order). Blocks are ordered by factor degree and root order, and by decreasing size inside an eigenvalue. Matrices with symbolic entries use the same algorithm over expressions, with eigenvalues from linear and quadratic factors.",
                   "The script form `jordanForm(m)` returns `{P, J}`."],
          examples={"Basic examples": ["jordan_form([[2, 1], [-1, 0]])", "jordan_form([[0, 1], [-1, 0]])",
                                       "%ws\njordanForm({{1, 2}, {3, 4}})"],
                    "Options": ["# radicals=True: cubic and quartic eigenvalues as radicals instead of root objects:",
                                "jordan_form([[0, 1, 0], [0, 0, 1], [2, 0, 0]], radicals=True)[1]"]},
          related=["matrix_exp", "dsolve", "roots"]),
    entry("matrix_exp", [("matrix_exp(m, t=None)", "exp(m), or exp(t m), as an exact matrix.")],
          setup=SETUP, guides=G, aliases=["matrixExp", "MatrixExp"], errors=ERR, algorithms=CREDITS,
          returns="a matrix (list of rows) of expressions",
          details=["A rational matrix goes through the exact Jordan form; a real matrix with complex eigenvalues gives sin and cos. Irreducible characteristic factors of degree three and more give `rootSum(m, exp(t z) c(z, t), z)` entries. The script function `matrixExp` uses this path for rational matrices and the Putzer formula for matrices with parameters."],
          examples={"Basic examples": ["matrix_exp([[0, 1], [-1, 0]], t)", "matrix_exp([[2, 1], [0, 2]], t)",
                                       "matrix_exp([[1, 2], [3, 4]])", "%ws\nmatrixExp({{1, 1}, {0, 1}})"],
                    "Scope": ["matrix_exp([[0, 1, 0], [0, 0, 1], [2, 0, 0]], t)[0][0]",
                              "matrix_exp([[1, -1], [1, 1]], t)"],
                    "Options": ["# t: exp(t m); radicals=True: radical eigenvalues; rootsum_degree: smallest factor degree written as rootSum:",
                                "matrix_exp([[0, 1], [-1, 0]], t=t)", "matrix_exp([[0, 1, 0], [0, 0, 1], [2, 0, 0]], t, radicals=True)[0][0]",
                                "matrix_exp([[0, 1, 0], [0, 0, 1], [2, 0, 0]], t, rootsum_degree=4)[0][0]"]},
          related=["jordan_form", "dsolve"]),
]
