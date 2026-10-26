# matrix_rank

> `matrix_rank(matrix, assumptions=None, report=False, method='auto')`  
> exact generic rank, with sufficient exceptional-parameter exclusions.

*Module:* `wolfsymb`

## Details

- Dense rational inputs with method=auto use direct exact FLINT operations. Rank first tries a modular full-rank certificate, falling back to exact rank if inconclusive. Symbolic, Gaussian, sparse and explicit-method inputs retain the general engine. One foreign FLINT call cannot be interrupted mid-call.
- The coefficient field is Q(i)(parameters), with exact zero tests after rational canonicalization. Floats, balls, transcendental matrix entries and algebraic extensions are rejected by these adapters.
- With report=True, conditions contains sufficient input-denominator and pivot conditions. Generic rank can drop outside this domain. Without a report unresolved conditions emit W_REGION with machine-readable condition text.
- Scoped assumptions are intersected with assumptions=. Singleton rational parameter equalities specialize before solving. Other undecided conditions remain explicit; general parameter stratification is not implemented.
- Native dense rational matrices are bounded to 1100000 list slots per matrix; native products to 1100000000 multiply-adds. These bounds are separate from explicit sparse densification. Large sparse arrays are not silently densified.
- Python pivot positions and sparse indices are zero-based. Mathematica/script sparse rules and Part positions are one-based. Sparse inputs are not automatically expanded to dense storage.

## Examples

### Basic examples

```python
matrix_rank([[a,0],[0,1]], assumptions=None, report=True, method='auto')
```
```text
= {'value': 2, 'conditions': [0 != a], 'assumptions': [], 'domain': 'Q(i)(parameters)', 'method': 'elimination'}
```

```python
matrix_rank([[a,0],[0,1]], assumptions='a=0')
```
```text
= 1
```

```ws
matrixRank({{a,0},{0,1}})
assuming(a=0, matrixRank({{a,0},{0,1}}))
```
```text
2
1
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `assumptions` |  | `None` |  |
| `report` |  | `False` |  |
| `method` |  | `'auto'` |  |

## Related functions

[`null_space`](null_space.md) · [`row_reduce`](row_reduce.md) · [`Assumptions`](Assumptions.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
