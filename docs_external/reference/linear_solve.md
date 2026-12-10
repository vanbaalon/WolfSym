# linear_solve

> `linear_solve(matrix, rhs=None, assumptions=None, report=False, method='auto', max_nnz=None, max_bytes=None)`  
> solves A X=B over the exact coefficient field.
>
> `linear_solve(matrix)`  
> builds a reusable square inverse operator.

*Module:* `wolfsymb`

## Details

- Dense rational inputs with method=auto use direct exact FLINT operations. Rank first tries a modular full-rank certificate, falling back to exact rank if inconclusive. Sparse rational inputs, larger dense ones and rectangular solves with method=auto use FLINT's exact rational RREF on a dense working copy of at most MAX_NATIVE_SLOTS = 25000000 entries (rows times columns plus right-hand sides); on a 300 x 400 sparse system this is about 4x faster than the general engine. Symbolic, Gaussian and explicit-method inputs retain the general engine. One foreign FLINT call cannot be interrupted mid-call.
- Native sparse rational calls (SparseArray, CooMatrix and dense inputs over 1100000 slots) also take max_bytes= (default MAX_BYTES, a quarter of physical memory): the dense working copy, the elimination (a lower estimate from the input sizes) and the result are estimated in bytes before they are allocated, and E_BUDGET_MEMORY (MemoryBudgetExceeded) is raised over the budget. Growth during one FLINT elimination is not predicted; memory_limit() guards the process as a whole.
- Results of null_space, row_reduce and linear_solve are bounded by max_nnz nonzeros (default MAX_RESULT_NNZ = 10000000). For rational input whose result could exceed it, an upper bound from the rank modulo 2^61-1 is checked before eliminating, so an oversized request is refused at once rather than after the work. The bound counts entries, not bytes: one entry can be one bit or thousands.
- The coefficient field is Q(i)(parameters), with exact zero tests after rational canonicalization. Floats, balls, transcendental matrix entries and algebraic extensions are rejected by these adapters.
- With report=True, conditions contains sufficient input-denominator and pivot conditions. Generic rank can drop outside this domain. Without a report unresolved conditions emit W_REGION with machine-readable condition text.
- Scoped assumptions are intersected with assumptions=. Singleton rational parameter equalities specialize before solving. Other undecided conditions remain explicit; general parameter stratification is not implemented.
- Native dense rational matrices are bounded to 1100000 list slots per matrix; native products to 1100000000 multiply-adds. These bounds are separate from explicit sparse densification. Large sparse arrays are not silently densified.
- Python pivot positions and sparse indices are zero-based. Mathematica/script sparse rules and Part positions are one-based. Sparse inputs are not automatically expanded to dense storage.
- Small univariate integer-polynomial square systems (order <=16, input degree <=32) use a direct fraction-free FLINT polynomial solve for all RHS together. Its determinant gives a sufficient nonzero condition. Active assumptions, rational-function coefficients and singular systems retain the specialization/general path.
- A vector RHS returns a vector; a matrix RHS returns matching solution columns. Sparse RHS yields sparse output. Rectangular consistent systems choose zero for free coordinates; report gives rank and methods. Inconsistent generic systems raise E_UNSUPPORTED_DOMAIN.
- With method=auto, dense nonsingular rational square systems use FLINT directly and solve all RHS columns together. Other inputs retain the existing solve_linear engine per RHS and its modular/Dixon/interpolation selection. Symbolic exact elimination returns its sufficient pivot certificate with the solution; modular/interpolation paths obtain one separately.
- With rhs=None, construction is bounded to a square nonsingular matrix of order at most 64. The resulting LinearSolveFunction caches its exact inverse for repeated multiplication.

## Examples

### Basic examples

```python
linear_solve(A, rhs=[1,0], assumptions=None, report=True, method='modular')
```
```text
= {'value': [2/3, -1/3], 'conditions': [], 'assumptions': [], 'domain': 'Q(i)(parameters)', 'rank': 2, 'methods': ['modular']}
```

```python
linear_solve([[1,2,3],[2,4,6]], [7,14])
```
```text
= [7, 0, 0]
```

```python
linear_solve([[1,2,3],[0,1,1]], [1,1], max_nnz=10, max_bytes=10**6)
```
```text
= [-1, 1, 0]
```

```ws
linearSolve({{2,1},{1,2}}, {1,0})
f := linearSolve({{2,1},{1,2}})
f({0,1})
```
```text
{2/3, -1/3}
{-1/3, 2/3}
```

### Scope

```python
linear_solve([[a,1],[1,a]], [[1,0],[0,1]], report=True)
```
```text
= {'value': [[a / (a^2 - 1), -1 / (a^2 - 1)], [-1 / (a^2 - 1), a / (a^2 - 1)]], 'conditions': [0 != a^2 - 1], 'assumptions': [], 'domain': 'Q(i)(parameters)', 'rank': 2, 'methods': ['polynomial_fflu', 'polynomial_fflu']}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `rhs` |  | `None` |  |
| `assumptions` |  | `None` |  |
| `report` |  | `False` |  |
| `method` |  | `'auto'` |  |
| `max_nnz` |  | `None` |  |
| `max_bytes` |  | `None` |  |

## Related functions

[`solve_linear`](solve_linear.md) · [`LinearSolveFunction`](LinearSolveFunction.md) · [`null_space`](null_space.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
