# row_reduce

> `row_reduce(matrix, assumptions=None, report=False, method='auto')`  
> exact reduced row-echelon form with generic domain information.

*Module:* `wolfsymb`

## Details

- Dense rational inputs with method=auto use direct exact FLINT operations. Rank first tries a modular full-rank certificate, falling back to exact rank if inconclusive. Symbolic, Gaussian, sparse and explicit-method inputs retain the general engine. One foreign FLINT call cannot be interrupted mid-call.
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

## Related functions

[`matrix_rank`](matrix_rank.md) · [`null_space`](null_space.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
