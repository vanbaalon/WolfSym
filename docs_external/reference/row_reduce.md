# row_reduce

> `row_reduce(matrix, assumptions=None, report=False, method='auto', max_nnz=None, max_bytes=None)`  
> exact reduced row-echelon form with generic domain information.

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
- RREF is reconstructed from the native homogeneous solution's pivot/free-variable expressions. Sparse inputs produce sparse RREF. Reports include rank and zero-based pivot columns.

## Examples

### Basic examples

```python
row_reduce([[a,b],[0,0]], assumptions='a>0', report=True, method='elimination')
```
```text
= {'value': [[1, b / a], [0, 0]], 'conditions': [], 'assumptions': [0 < a], 'domain': 'Q(i)(parameters)', 'rank': 1, 'pivots': [0], 'method': 'elimination'}
```

```python
row_reduce([[1,2],[2,4]], max_nnz=10, max_bytes=10**6)
```
```text
= [[1, 2], [0, 0]]
```

```ws
rowReduce({{1,2,3},{2,4,6}})
```
```text
{{1, 2, 3}, {0, 0, 0}}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `assumptions` |  | `None` |  |
| `report` |  | `False` |  |
| `method` |  | `'auto'` |  |
| `max_nnz` |  | `None` |  |
| `max_bytes` |  | `None` |  |

## Related functions

[`matrix_rank`](matrix_rank.md) · [`null_space`](null_space.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
