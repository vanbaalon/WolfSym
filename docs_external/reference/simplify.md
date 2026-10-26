# simplify

> `simplify(e)`  
> the simplest equal form found by a deterministic best-first search over exact moves at any subexpression.
>
> `simplify(e, report=True)`  
> the search report: value, trace, status, trust and the side conditions the result assumes.
>
> `simplify(e, propose=f, estimate=h)`  
> uses a strategy: `f(state)` proposes moves, `h(state)` is added to the cost when ordering the frontier.

*Module:* `wolfsymb`

## Details

- Moves: expand, together, cancel, factor, factor_terms, apart, collect, pairwise merges of terms, the assumption-guarded rules (`sqrt` and `log` of quantities known positive or negative from the symbols' declarations, exp(log z) = z, log(exp z) = z for real z) and the Pythagorean rewrites (sin² + cos² = 1, cosh² − sinh² = 1).
- Exact values first (`trig.exact_values`, the simplify level of the L0 rules): sin, cos, tan, sec, csc, cot at rational multiples of π with denominators 5, 8, 10, 12 (nested radicals; 1, 2, 3, 4, 6 are folded when built), asin, acos, atan at those values (atan(2 − √3) = π/12), polygamma(1, 1/4) = π² + 8 Catalan and polygamma(1, 3/4) = π² − 8 Catalan. Expressions with sec, csc, cot (sech, csch, coth) are also searched through sin and cos (and tan through sin/cos), and trigonometric results go through `trig_simplify` (constants detected: sec² − tan² → 1).
- Deterministic: the search is bounded by `max_states` (200) expanded states and `patience` (50 expansions without improvement), never by the clock, so the result is the same on every machine. `budget=Budget(seconds=s)` is only a hard abort (default 60 s), reported as status `"time"`.
- Domain conditions: cancelling a common factor drops points where it vanishes; `report=True` lists those factors in `conditions` (the result equals the input wherever they are nonzero).
- Report keys: `value`, `cost_before`, `cost_after`, `trace` (`{action, result, cost}` from the input to `value`), `states`, `status` (`"complete"`, `"stalled"`, `"budget"`, `"time"`), `trust` (`"certified"`: every step is an exact kernel operation) and `conditions`.
- Options: `measure` (`"leaf_count"` default, `"tree_size"`, `"dag_size"`, `"term_count"`, `"depth"`), `max_candidates` (64 default moves per state). Moves are dicts `{path, op, indices, inner_op, var, prior}` (see `default_actions`); `propose` returning `None` or `[]` falls back to the default moves.
- Mathematica: `Simplify` (with `TransformationFunctions` and `ComplexityFunction` playing the roles of `propose` and `measure`).

## Examples

### Basic examples

```python
simplify(x/(x + 1) + 1/(x + 1))
```
```text
= 1
```

```python
simplify(a*x + b*x + a*y + b*y)
```
```text
= (a + b) * (x + y)
```

```python
simplify(sin(x)**2 + cos(x)**2)
```
```text
= 1
```

### Scope

Assumption-guarded rules:


```python
simplify(sqrt(p**2)), simplify(sqrt(n**2)), simplify(exp(log(x + 1)))
```
```text
= (p, -n, x + 1)
```

Moves act inside function arguments and on selected terms of a sum:


```python
e = exp((x**2 - 1)/(x - 1)) + y**2 + 2*y + 1
r = simplify(e, report=True)
r['value'], r['conditions']
```
```text
= (y * (y + 2) + exp(x + 1) + 1, [x - 1])
```

```python
[(s['action']['path'], s['action']['op'], s['action']['inner_op']) for s in r['trace']]
```
```text
= [([3, 0], 'together', ''), ([], 'merge_terms', 'factor')]
```

### Options

```python
simplify(1/(x**2 - 1) + x/(x + 1), measure='term_count')
```
```text
= (x^2 - x + 1) / (x^2 - 1)
```

A strategy that only proposes factor at the root:


```python
simplify(x**2 + 2*x + 1, propose=lambda s: [{'path': [], 'op': 'factor', 'prior': 1.0}])
```
```text
= (x + 1)^2
```

```python
simplify((x + 1)**2 - x**2 - 2*x, max_states=50, max_candidates=16, patience=10)
```
```text
= 1
```

```python
simplify(1/x + 1/y, estimate=lambda e: 0.0)
```
```text
= 1 / x + 1 / y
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

The result does not depend on the machine: the same states, the same value


```python
simplify(e, report=True)['states'] == r['states']
```
```text
= True
```

### Possible issues

Default merges are pairwise, so three-term groups need an explicit move:


```python
apply_action(y**2 + 2*y + 1 + exp(x), {'path': [], 'op': 'merge_terms', 'indices': [0, 1, 2], 'inner_op': 'factor'})
```
```text
= (y + 1)^2 + exp(x)
```

log(p^3) and 3 log(p) have the same leaf count; ties keep the first form found:


```python
simplify(log(p**3))
```
```text
= log(p^3)
```

### Exact values

```python
simplify(sin(pi/12)), simplify(cos(pi/5)), simplify(atan(2 - sqrt(3)))
```
```text
= (sqrt(2) * (sqrt(3) - 1) / 4, (sqrt(5) + 1) / 4, pi / 12)
```

```python
simplify(sec(x)**2 - tan(x)**2)
```
```text
= 1
```

```python
simplify(polygamma(1, Fraction(1, 4)) - pi**2)
```
```text
= 8 * Catalan
```

### Scripts

```ws
simplify((x^2 - 1)/(x - 1))
```
```text
x + 1
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `propose` |  | `None` | Optional function expr -> list of actions (dictionaries as returned by default_actions) that supplies the moves to try in each state; when it returns an empty list the default moves are used, and None (default) always uses the defaults. |
| `estimate` |  | `None` | Optional function expr -> float added to the cost of a state to order the search frontier (lower is better, like a heuristic in A*); None (default) adds 0. |
| `measure` | str | `'leaf_count'` | Complexity measure that is minimised: 'leaf_count' (default), 'tree_size', 'dag_size', 'term_count' or 'depth'; trigonometric post-simplification is applied only for 'leaf_count'. |
| `budget` | Budget \| None | `None` | ``budget=Budget(seconds=s)`` adds a hard wall-clock abort (default 60 s), reported as status "time". Moves: expand, together, cancel, factor, factor_terms, apart, collect, pairwise merges, the assumption-guarded rules (sqrt and log of positive quantities, exp(log z) = z, log(exp z) = z for real z) and the Pythagorean rewrites (sin^2 + cos^2 = 1, cosh^2 - sinh^2 = 1). |
| `max_states` | int | `200` | The search is deterministic: it is bounded by ``max_states`` expanded states (and ``patience`` expansions without improvement), never by the clock, so the result is the same on every machine. |
| `max_candidates` | int | `64` | Maximum number of default moves generated per search state (default 64), passed to default_actions. |
| `patience` | int | `50` | The search is deterministic: it is bounded by ``max_states`` expanded states (and ``patience`` expansions without improvement), never by the clock, so the result is the same on every machine. |
| `report` | bool | `False` | ``report=True`` returns ``{"value", "cost_before", "cost_after", "trace", "states", "status", "trust", "conditions"}``: ``status`` is "complete", "stalled", "budget" (states) or "time"; ``conditions`` lists the factors whose nonvanishing the result assumes (denominators cancelled along the way, e.g. x - 1 for (x^2 - 1)/(x - 1) -> x + 1); ``trust`` is "certified" (every step is an exact kernel operation, valid where the conditions hold). |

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
