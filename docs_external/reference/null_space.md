# null_space

> `null_space(matrix, assumptions=None, report=False, method='auto')`  
> rows forming a deterministic exact right-nullspace basis.

*Module:* `wolfsymb`

## Details

- Dense rational inputs with method=auto use direct exact FLINT operations. Rank first tries a modular full-rank certificate, falling back to exact rank if inconclusive. Symbolic, Gaussian, sparse and explicit-method inputs retain the general engine. One foreign FLINT call cannot be interrupted mid-call.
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

## Related functions

[`matrix_rank`](matrix_rank.md) · [`linear_solve`](linear_solve.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
