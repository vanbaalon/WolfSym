# default_actions

> `default_actions(e, max_candidates=64)`  
> the kernel's default candidate moves for e, breadth-first from the root.

*Module:* `wolfsymb`

## Details

- Each move is a dict `{"path", "op", "indices", "inner_op", "var", "prior"}`: apply `op` at `subexpr(e, path)`; for `op == "merge_terms"` apply `inner_op` to the sum of the chosen `indices` of that sum.
- At each sum, product and power: `expand`, `together`, `cancel`, `factor`, `factor_terms`; at sums also `apart` and `collect` in up to three symbols, and pairwise `merge_terms` of terms that are fractions or share a symbol.
- These are the moves `simplify` tries when no strategy is given (or it returns nothing).

## Examples

### Basic examples

```python
[(m['path'], m['op']) for m in default_actions(1/x + 1/y, 5)]
```
```text
= [([], 'expand'), ([], 'together'), ([], 'cancel'), ([], 'factor'), ([], 'factor_terms')]
```

### Scope

```python
acts = default_actions(1/x + 1/y + y, 64)
[(m['op'], m['indices'], m['inner_op'], m['var']) for m in acts if m['op'] in ('merge_terms', 'apart')][:4]
```
```text
= [('apart', [], '', x), ('apart', [], '', y), ('merge_terms', [0, 1], 'together', None), ('merge_terms', [0, 2], 'together', None)]
```

```python
len(default_actions(exp((x**2 - 1)/(x - 1)) + y**2 + 2*y + 1))
```
```text
= 51
```

### Options

```python
len(default_actions(1/x + 1/y + y, max_candidates=3))
```
```text
= 3
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `max_candidates` | int | `64` | Maximum number of moves returned (default 64); candidates are collected breadth-first from the root of the expression and the list is cut at this length. |

## Algorithms and credits

- Design (WolfSymb): the kernel executes, checks and records every step; a strategy only proposes and
  ranks moves. Each move is an exact kernel operation, so the result is equal to the input by
  construction (`trust == "exact"`), and a trace replays exactly with `apply_action`. The same search
  is available in C++ (`cpp/tools/simplify.hpp`), so learned policies in `wolf_neural_module/` can
  drive it in-process. See docs_external/search_tools.md.
- Search: best-first over states ordered by cost + estimate, the ordering of A* (P. E. Hart,
  N. J. Nilsson, B. Raphael, *A formal basis for the heuristic determination of minimum cost paths*,
  IEEE Trans. SSC 4 (1968), [doi:10.1109/TSSC.1968.300136](https://doi.org/10.1109/TSSC.1968.300136));
  the estimate need not be admissible, so the result is the best state found, not a proven optimum.
  Ties go to the higher `prior`, then to insertion order (deterministic).
- Default measure: Mathematica's `LeafCount` of the held FullForm (see `leaf_count`).
- Mathematica analogue: `Simplify[e, TransformationFunctions -> ..., ComplexityFunction -> ...]`.

## Related functions

[`apply_action`](apply_action.md) · [`simplify`](simplify.md) · [`subexpr`](subexpr.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
