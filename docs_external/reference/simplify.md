# simplify

> `simplify(e)`  
> a best-first search over exact moves (expand, together, factor, apart, collect, merges, ... at any subexpression) returning the cheapest form found and its trace.
>
> `simplify(e, propose=f, estimate=h)`  
> uses a strategy: `f(state)` proposes moves, `h(state)` is added to the cost when ordering the frontier.

*Module:* `wolfsymb`

## Details

- Mathematica: `Simplify` restricted to rational operations; `propose` and `measure` play the roles of `TransformationFunctions` and `ComplexityFunction`.
- Options: `measure` (`"leaf_count"` default, `"tree_size"`, `"dag_size"`, `"term_count"`, `"depth"`), `budget` (time, default one second), `max_states` (2000), `max_candidates` (64 default moves per state), `patience` (200 expansions without improvement; 0 disables).
- Returns a dict: `value`, `cost_before`, `cost_after`, `trace` (list of `{action, result, cost}` from the input to `value`), `states`, `status` (`"complete"`, `"stalled"` or `"budget"`) and `trust` (always `"exact"`).
- Moves are dicts `{path, op, indices, inner_op, var, prior}` (see `default_actions`); only value-preserving operations are accepted. `propose` returning `None` or `[]` falls back to the default moves. Exceptions in a strategy propagate.
- Deterministic for deterministic strategies; for reproducible data use `budget=Budget(seconds=0)` (no time limit) and rely on `max_states`/`patience`.
- It does not use identities between atoms (trigonometric, exponential); it only reorganises rational structure.

## Examples

### Basic examples

```python
simplify(x/(x + 1) + 1/(x + 1))['value']
```
```text
= 1
```

```python
r = simplify(a*x + b*x + a*y + b*y)
r['value'], r['cost_before'], r['cost_after'], r['status']
```
```text
= ((a + b) * (x + y), 13.0, 7.0, 'complete')
```

### Scope

Moves act inside function arguments and on selected terms of a sum:


```python
e = exp((x**2 - 1)/(x - 1)) + y**2 + 2*y + 1
r = simplify(e, budget=Budget(seconds=0))
r['value']
```
```text
= y * (y + 2) + exp(x + 1) + 1
```

```python
[(s['action']['path'], s['action']['op'], s['action']['inner_op']) for s in r['trace']]
```
```text
= [([3, 0], 'together', ''), ([], 'merge_terms', 'factor')]
```

### Options

```python
simplify(1/(x**2 - 1) + x/(x + 1), measure='term_count')['value']
```
```text
= (x^2 - x + 1) / (x^2 - 1)
```

A strategy that only proposes factor at the root:


```python
simplify(x**2 + 2*x + 1, propose=lambda s: [{'path': [], 'op': 'factor', 'prior': 1.0}])['value']
```
```text
= (x + 1)^2
```

### Properties and relations

The trace replays exactly with apply_action:


```python
v = e
for s in r['trace']:
    v = apply_action(v, s['action'])
v == r['value']
```
```text
= True
```

### Possible issues

Default merges are pairwise, so (y + 1)^2 above (three terms) was not found; propose it explicitly:


```python
apply_action(y**2 + 2*y + 1 + exp(x), {'path': [], 'op': 'merge_terms', 'indices': [0, 1, 2], 'inner_op': 'factor'})
```
```text
= (y + 1)^2 + exp(x)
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

[`default_actions`](default_actions.md) · [`apply_action`](apply_action.md) · [`measure`](measure.md) · [`merge_terms`](merge_terms.md) · [`apply_op`](apply_op.md) · [`leaf_count`](leaf_count.md) · [`Budget`](Budget-class.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
