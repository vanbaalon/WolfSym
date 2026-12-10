# Exact matrices and sparse coefficient systems

Exact Q(i)(parameters) matrix adapters with direct FLINT rational matrix operations and the existing modular, Dixon, interpolation and elimination engines. Generic results retain sufficient domain conditions; no numerical rank or spectral approximations.

## Storage and coefficients

- [`PackedMatrix`](PackedMatrix.md) — copies an exact rational matrix into immutable reusable native storage.
- [`SparseArray`](SparseArray.md) — an immutable zero-default exact sparse array.
- [`CooMatrix`](CooMatrix.md) — an exact rational matrix as zero-based triplets, packed straight into FLINT by the exact linear-algebra routines.
- [`coefficient_arrays`](coefficient_arrays.md) — sparse coefficient tensors ordered by total polynomial degree.

## Linear systems

- [`linear_solve`](linear_solve.md) — solves A X=B over the exact coefficient field.
- [`LinearSolveFunction`](LinearSolveFunction.md) — a bounded reusable exact inverse operator.
- [`row_reduce`](row_reduce.md) — exact reduced row-echelon form with generic domain information.
- [`matrix_rank`](matrix_rank.md) — exact generic rank, with sufficient exceptional-parameter exclusions.
- [`null_space`](null_space.md) — rows forming a deterministic exact right-nullspace basis.
- [`independent_rows`](independent_rows.md) — zero-based indices of the first maximal set of independent rows, by elimination modulo a prime.

## Operations

- [`matrix_dot`](matrix_dot.md) — exact last/first-axis contraction of arrays.
- [`matrix_transpose`](matrix_transpose.md) — transposes a rank-two exact matrix, retaining sparse storage.
- [`matrix_det`](matrix_det.md) — an exact square determinant.
- [`matrix_inverse`](matrix_inverse.md) — an exact square inverse with singularity and generic-domain checks.
- [`matrix_power`](matrix_power.md) — exact integer powers by repeated squaring.

## Eigensystems

- [`matrices.exact_eigensystem`](matrices.exact_eigensystem.md) — exact eigenvalues and eigenvectors as Mathematica's `Eigensystem`.

## Integer lattices

- [`lattice_reduce`](lattice_reduce.md) — FLINT LLL reduction of an integer row lattice.
- [`hermite_decomposition`](hermite_decomposition.md) — the Hermite normal form H of an integer matrix and a unimodular U with U.A = H (Mathematica's HermiteDecomposition).
- [`hermite_normal_form`](hermite_normal_form.md) — the Hermite normal form of an integer matrix, without the transformation.
- [`saturate`](saturate.md) — a Z-basis (Hermite form) of span_Q(rows of A) intersected with Z^n, for a rational matrix A.
- [`congruence_kernel`](congruence_kernel.md) — a Z-basis (Hermite form) of { z in Z^r : z.A = 0 mod m } for an r x c integer matrix A.
- [`integer_kernel`](integer_kernel.md) — a Z-basis of { z in Z^r : z.A = 0 } (rows).
- [`howell_form`](howell_form.md) — the Howell form of the integer matrix A over Z/m (its nonzero rows).
- [`short_vectors`](short_vectors.md) — the nonzero vectors v of the row lattice of L with |v| <= radius, one of each pair +-v, shortest first.
- [`closest_vector`](closest_vector.md) — (v, |v - target|^2) for a lattice vector v closest to the rational target.
- [`affine_integer_points`](affine_integer_points.md) — the integer points x = t x0 + sum z_k B_k (t, z_k integers) of an affine family, saturated and LLL-reduced.
