# matrix_inverse

> `matrix_inverse(matrix, assumptions=None, report=False)`  
> an exact square inverse with singularity and generic-domain checks.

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
- Over Q(symbols) without assumptions the inverse is the fraction-free Gauss-Jordan form of [M | I] (M the matrix with each row cleared of its denominators), which ends as [d I | adj]; each entry adj_ij L_j / d is reduced to lowest terms, as Mathematica's `Inverse`. Its condition is det != 0, reported with report=True; the entries carry it (no warning).

## Examples

### Basic examples

```python
matrix_inverse([[a,1],[1,a]], assumptions=None, report=True)
```
```text
= {'value': [[a / (a^2 - 1), -1 / (a^2 - 1)], [-1 / (a^2 - 1), a / (a^2 - 1)]], 'conditions': [0 != a^2 - 1], 'assumptions': [], 'domain': 'Q(i)(parameters)', 'method': 'fraction_free'}
```

```python
matrix_inverse([[a, b, 3], [1, a, b], [0, 1, a]])
```
```text
= [[(a^2 - b) / (a^3 - 2 * a * b + 3), (3 - a * b) / (a^3 - 2 * a * b + 3), (b^2 - 3 * a) / (a^3 - 2 * a * b + 3)], [-a / (a^3 - 2 * a * b + 3), a^2 / (a^3 - 2 * a * b + 3), (3 - a * b) / (a^3 - 2 * a * b + 3)], [1 / (a^3 - 2 * a * b + 3), -a / (a^3 - 2 * a * b + 3), (a^2 - b) / (a^3 - 2 * a * b + 3)]]
```

```ws
inverse({{2,1},{1,2}})
```
```text
{{2/3, -1/3}, {-1/3, 2/3}}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `assumptions` |  | `None` |  |
| `report` |  | `False` |  |

## Algorithms and credits

E. H. Bareiss, Sylvester's identity and multistep integer-preserving Gaussian elimination, Math. Comp. 22 (1968); P. Nakos, P. Turner, R. Williams, Fraction-free algorithms for linear and polynomial equations, ACM SIGSAM Bulletin 31 (1997). FLINT fmpq_mpoly arithmetic and gcds.

## Related functions

[`linear_solve`](linear_solve.md) · [`matrix_power`](matrix_power.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
