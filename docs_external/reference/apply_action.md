# apply_action

> `apply_action(e, move)`  
> applies one move (a dict as returned by `default_actions`) with exactly the semantics of `simplify`.

*Module:* `wolfsymb`

## Details

- Keys: `path` (indices into `Expr.args`), `op` (`expand`, `together`, `cancel`, `factor`, `factor_terms`, `apart`, `collect` or `merge_terms`), `indices` and `inner_op` for merges, `var` for `apart`/`collect`; missing keys default.
- Only value-preserving operations are accepted; `numerator`, `denominator` and unknown names raise `UnsupportedDomainError`.
- The spine above the path is rebuilt through L0 (as `replace_at`).

## Examples

### Basic examples

```python
apply_action(1/x + 1/y, {'path': [], 'op': 'together'})
```
```text
= (x + y) / (x * y)
```

```python
apply_action(sin(x**2 + 2*x + 1), {'path': [0], 'op': 'factor'})
```
```text
= sin((x + 1)^2)
```

### Scope

```python
apply_action(1/x + 1/y + y, {'path': [], 'op': 'merge_terms', 'indices': [1, 2], 'inner_op': 'together'})
```
```text
= y + (x + y) / (x * y)
```

```python
apply_action(1/(x**2 - 1) + y, {'path': [], 'op': 'apart', 'var': x})
```
```text
= y + 1 / (2 * (x - 1)) - 1 / (2 * (x + 1))
```

### Possible issues

```python
# raises: numerator does not preserve the value
apply_action(1/x + 1/y, {'path': [], 'op': 'numerator'})
```
```text
! UnsupportedDomainError: simplify: 'numerator' is not a simplification move
```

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

[`default_actions`](default_actions.md) · [`simplify`](simplify.md) · [`apply_op`](apply_op.md) · [`replace_at`](replace_at.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
