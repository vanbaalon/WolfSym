# Numerical spectra and matrix functions

Dense and sparse eigenpairs, homogeneous pencils, matrix exponentials and numerical rank.

## Spectra

- [`eigensystem`](eigensystem.md) — Numerical right eigenpairs and diagnostics for A v = lambda B v.
- [`eigenvalues`](eigenvalues.md) — Exact ordinary values, or explicit numerical values; generalized results preserve alpha/beta.
- [`eigenvectors`](eigenvectors.md) — Exact eigenvectors of exact input, numerical normalized right eigenvectors otherwise; columns.

## Matrix functions

- [`numerical_matrix_exp`](numerical_matrix_exp.md) — Numerical matrix exponential, including defective matrices.
- [`numerical_rank`](numerical_rank.md) — Tolerance-dependent rank from singular values, separate from exact matrix_rank.
