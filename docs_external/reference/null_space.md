# null_space

> `null_space(matrix, assumptions=None, report=False, method='auto', max_nnz=None, max_bytes=None)`  
> rows forming a deterministic exact right-nullspace basis.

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
- Each free coordinate is set to one in its basis vector and the other free coordinates to zero. For basis rows N, A.Transpose(N)=0; basis normalization need not match Mathematica. Reports give rank and nullity. Sparse input gives a sparse matrix, including a (0,n) trivial nullspace.

## Examples

### Basic examples

```python
null_space([[1,2,3],[2,4,6]], assumptions=None, report=True, method='modular')
```
```text
= {'value': [[-2, 1, 0], [-3, 0, 1]], 'conditions': [], 'assumptions': [], 'domain': 'Q(i)(parameters)', 'rank': 1, 'nullity': 2, 'method': 'modular'}
```

```python
null_space(SparseArray({(0,0):1,(0,1):2}, (1,2)), max_nnz=10, max_bytes=10**6).normal()
```
```text
= [[-2, 1]]
```

```ws
nullSpace({{1,1},{2,2}})
```
```text
{{-1, 1}}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `assumptions` |  | `None` |  |
| `report` |  | `False` |  |
| `method` |  | `'auto'` |  |
| `max_nnz` |  | `None` | ``max_nnz`` (default MAX_RESULT_NNZ) bounds the nonzeros of the result; for rational input a bound from the rank modulo a prime is checked before eliminating. |
| `max_bytes` |  | `None` | ``max_bytes`` (default MAX_BYTES, a quarter of physical memory) bounds the estimated working copy and result of the native rational path. |

## Related functions

[`matrix_rank`](matrix_rank.md) · [`linear_solve`](linear_solve.md) · [`independent_rows`](independent_rows.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
