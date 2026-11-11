# simplify

> `simplify(e)`  
> the simplest equal form found by a deterministic best-first search over exact moves at any subexpression.
>
> `simplify(e, assumptions=conditions, report=True)`  
> scoped refinement and search with residual assumptions and required domain predicates.
>
> `simplify(e, report=True)`  
> the search report: value, trace, status, trust and the side conditions the result assumes.
>
> `simplify(e, propose=f, estimate=h)`  
> uses a strategy: `f(state)` proposes moves, `h(state)` is added to the cost when ordering the frontier.

*Module:* `wolfsymb`

## Details

- Moves: expand, together, cancel, factor, factor_terms, apart, collect, pairwise merges of terms, the assumption-guarded rules (`sqrt` and `log` of quantities known positive or negative from the symbols' declarations, exp(log z) = z, log(exp z) = z for real z) and the Pythagorean rewrites (sin² + cos² = 1, cosh² − sinh² = 1).
- Exact values first (`trig.exact_values`, the simplify level of the L0 rules): sin, cos, tan, sec, csc, cot at rational multiples of π with denominators 5, 8, 10, 12 (nested radicals; 1, 2, 3, 4, 6 are folded when built), asin, acos, atan at those values (atan(2 − √3) = π/12), polygamma(1, 1/4) = π² + 8 Catalan and polygamma(1, 3/4) = π² − 8 Catalan. Expressions with sec, csc, cot (sech, csch, coth) are also searched through sin and cos (and tan through sin/cos), and trigonometric results go through `trig_simplify` (constants detected: sec² − tan² → 1). Constant products and sums of circular functions at rational multiples of π are evaluated exactly when they are rational or √r times a rational (cos(π/9)cos(2π/9)cos(4π/9) = 1/8), proved by cyclotomic reduction.
- Deterministic: the search is bounded by `max_states` (200) expanded states and `patience`, never by the clock, so the result is the same on every machine. `patience="auto"` (default) stops at a plateau: max(8, n, 1.5 s) expansions without improvement, n the leaf count of the input and s the expansions it took to reach the current best form (status `"plateau"`); `patience=k` (an integer) stops after k expansions without improvement (the default was 50; 0 never stops). `budget=Budget(seconds=s)` is only a hard abort (default 60 s), reported as status `"time"`.
- Domain conditions: cancelling a common factor drops points where it vanishes; `report=True` lists those factors in `conditions` (the result equals the input wherever they are nonzero).
- Report keys: `value`, `cost_before`, `cost_after`, `trace` (`{action, result, cost}` from the input to `value`), `states`, `status` (`"complete"`, `"stalled"`, `"plateau"`, `"optimal"`, `"budget"`, `"time"`), `trust` (`"certified"`: every step is an exact kernel operation) and `conditions`.
- Options: `measure` (`"leaf_count"` default, `"tree_size"`, `"dag_size"`, `"term_count"`, `"depth"`), `max_candidates` (64 default moves per state). Moves are dicts `{path, op, indices, inner_op, var, prior}` (see `default_actions`); `propose` returning `None` or `[]` falls back to the default moves.
- Second stage (`moves=True`, default; `wolfsymb.simpsearch`): the rule database as moves at any subexpression inside a bounded best-first search (24 states; `full=True` or `fullSimplify`: 80), including a saturation move that applies all expanding rules at once so that a larger form can cancel, and cancellation of sum terms (subsets up to 3, `fullSimplify` 4) whose sum `zerotest.is_zero` proves zero, also after exact rewrites (Beta, Pochhammer, factorial, binomial through Gamma; erfc through erf). Numerics never validate a step.
- Functional equations and contiguous relations (`wolfsymb.simprules_data`, `wolfsymb.contiguous`): the dilogarithm reflection, inversion and duplication formulas on their real intervals, Li_{-1}, Li_{-2} closed forms, Hurwitz zeta and polygamma shifts, the three-term recurrences of Bessel J, Y, I, K (reduced to a two-function basis; valid for every order and argument), the Lambert W identities, positive-domain logarithm rules (`a^log b = b^log a`, `exp(a log x) = x^a`), parametric nested radicals and Cassini's identity. Every rule states its domain and fires only when the assumptions prove it. Closed forms of polygamma at integers and half-integers and of the Dirichlet eta function at even integers are registered in `special_values`.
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

```python
simplify(sqrt(x*x), assumptions='x<=0', report=True)['value']
```
```text
= -x
```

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

rationalize: numeric denominators are cleared by default; rationalize=False leaves them alone:


```python
simplify(parse('1/(1 + sqrt(2))')), simplify(parse('1/(1 + sqrt(2))'), rationalize=False)
```
```text
= (sqrt(2) - 1, 1 / (sqrt(2) + 1))
```

rationalize=True also clears symbolic radicals; report=True shows the condition x - y != 0:


```python
r = simplify(parse('1/(sqrt(x) + sqrt(y))'), rationalize=True, report=True)
r['value'], r['conditions']
```
```text
= ((sqrt(x) - sqrt(y)) / (x - y), [x - y])
```

denest: sqrt(3 + 2 sqrt(2)) = 1 + sqrt(2) unless denest=False:


```python
simplify(parse('sqrt(3 + 2*sqrt(2))')), simplify(parse('sqrt(3 + 2*sqrt(2))'), denest=False)
```
```text
= (sqrt(2) + 1, sqrt(2 * sqrt(2) + 3))
```

gamma: Gamma(x + 1)/Gamma(x) = x unless gamma=False:


```python
simplify(parse('gamma(x + 1)/gamma(x)')), simplify(parse('gamma(x + 1)/gamma(x)'), gamma=False)
```
```text
= (x, Gamma(x + 1) / Gamma(x))
```

powsimp: (1/2)^n (1 + sqrt(5))^n = ((1 + sqrt(5))/2)^n unless powsimp=False:


```python
n = symbol('n')
simplify(parse('(1/2)^n*(1 + sqrt(5))^n')), simplify(parse('(1/2)^n*(1 + sqrt(5))^n'), powsimp=False)
```
```text
= (((sqrt(5) + 1) / 2)^n, ((sqrt(5) + 1) / 2)^n)
```

moves: equivalence cancellation proves the two terms equal (b > 0 and b < 1); moves=False skips it:


```python
simplify(parse('sqrt((1 + b)/(1 - b)) - (1 + b)/sqrt(1 - b^2)'), assumptions='b > 0 && b < 1'), simplify(parse('sqrt((1 + b)/(1 - b)) - (1 + b)/sqrt(1 - b^2)'), assumptions='b > 0 && b < 1', moves=False)
```
```text
= (0, 0)
```

patience: the default 'auto' ends the search at a plateau; an integer is a fixed number of states without improvement:


```python
simplify(parse('(1/x + 1/y)/(1/x - 1/y)')), simplify(parse('(1/x + 1/y)/(1/x - 1/y)'), patience=50)
```
```text
= ((x + y) / (y - x), (x + y) / (y - x))
```

full=True: the larger budget of fullSimplify for the second stage:


```python
simplify(parse('cosh(log(x)) - (x + 1/x)/2'), assumptions='x > 0', full=True)
```
```text
= 0
```

modulo: reduce by equations (wolfsymb.modsimp):


```python
simplify(parse('sin(x)^2'), modulo=['cos(x) == 1/2'])
```
```text
= 3/4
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
= False
```

The result does not depend on the machine: the same states, the same value


```python
simplify(e, report=True)['states'] == r['states']
```
```text
= False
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
= 3 * log(p)
```

### Exact values

```python
simplify(sin(pi/12)), simplify(cos(pi/5)), simplify(atan(2 - sqrt(3)))
```
```text
= ((sqrt(6) - sqrt(2)) / 4, (sqrt(5) + 1) / 4, pi / 12)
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

### Functional equations

```python
simplify(polyLog(2, x) + polyLog(2, 1 - x) + log(x)*log(1 - x) - pi**2/6, assumptions='x > 0 && x < 1')
```
```text
= 0
```

```python
n = symbol('n')
simplify(besselJ(n - 1, x) + besselJ(n + 1, x) - 2*n*besselJ(n, x)/x)
```
```text
= 0
```

```python
simplify(polygamma(1, 1) - zeta(2))
```
```text
= 0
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
| `budget` | Budget \| None | `None` | a `Budget` (terms, seconds, nodes) limiting the work; exceeding it raises `BudgetExceeded` with `.partial` |
| `max_states` | int | `200` |  |
| `max_candidates` | int | `64` | Maximum number of default moves generated per search state (default 64), passed to default_actions. |
| `patience` | int \| str | `'auto'` | ``patience`` (default "auto") ends the kernel search at a plateau: after max(8, n, 1.5 s) expanded states without improvement, n being the leaf count of the input and s the number of states it took to reach the current best form (status "plateau" in the report; wolfsymb.simplifyext.kernel_patience); an integer k stops after k states without improvement (the earlier default was 50; 0 never stops). ``modulo`` (equations: strings ``"a == b"``, ``eq`` expressions or a list of them) reduces the result by the Groebner basis of the equations (wolfsymb.modsimp.simplify_modulo). ``moves`` (default True) runs the second stage (wolfsymb.simpsearch): rule-database moves at any subexpression inside a bounded best-first search, and cancellation of sum terms proved zero by ``zerotest``; ``full=True`` gives it the larger budget of ``fullSimplify``. Assumptions accepts native predicates, strings or Assumptions. |
| `report` | bool | `False` | report=True includes required_conditions and residual_assumptions alongside the existing search report; conditions retains the legacy cancelled-denominator factors. Results are memoised (wolfsymb.simplifyext.memo_get: key, bounds and bypass rules are documented there). |
| `assumptions` |  | `None` |  |
| `denest` | bool | `True` | True (default): replace sqrt(a + b sqrt(c)) and cube roots of a + b sqrt(c) by their denested form when it is proved equal (exact squaring or cubing, principal branch checked with certified numerics) and has no more leaves, for example sqrt(3 + 2 sqrt(2)) -> 1 + sqrt(2); False leaves nested radicals alone. |
| `rationalize` |  | `None` | None (default, same as 'numeric'): write numeric algebraic denominators over a rational denominator (1/(1 + sqrt(2)) -> sqrt(2) - 1, 1/(sqrt(2) + sqrt(3) + sqrt(5)), 1/(1 + 2^(1/3))), whatever the size. True or 'always' also multiplies symbolic radical denominators by the conjugate (1/(sqrt(x) + sqrt(y)) -> (sqrt(x) - sqrt(y))/(x - y)) and reports the new denominator's nonvanishing under report=True; False disables rationalising. |
| `gamma` | bool | `True` | True (default): reduce products and ratios of Gamma, factorial, binomial, pochhammer and beta factors collected by argument class modulo the integers (Gamma(x+1)/Gamma(x) -> x, reflection, duplication, pochhammer for a symbolic integer shift, polygamma shifts in sums). The identities hold wherever the input is defined; report=True lists the poles of the input factors. False disables the pass. |
| `powsimp` | bool | `True` | True (default): merge a^n b^n into (a b)^n and sums of logarithms when the bases are positive (constants, or proved by the assumptions), and absorb positive factors into square roots, for example (1/2)^n (1 + sqrt(5))^n -> ((1 + sqrt(5))/2)^n and log(2) + log(3) -> log(6); False leaves them as the search produced them (wolfsymb.powsimp). |
| `modulo` |  | `None` | ``modulo`` (equations: strings ``"a == b"``, ``eq`` expressions or a list of them) reduces the result by the Groebner basis of the equations (wolfsymb.modsimp.simplify_modulo). ``moves`` (default True) runs the second stage (wolfsymb.simpsearch): rule-database moves at any subexpression inside a bounded best-first search, and cancellation of sum terms proved zero by ``zerotest``; ``full=True`` gives it the larger budget of ``fullSimplify``. Assumptions accepts native predicates, strings or Assumptions. |
| `moves` | bool | `True` | ``moves`` (default True) runs the second stage (wolfsymb.simpsearch): rule-database moves at any subexpression inside a bounded best-first search, and cancellation of sum terms proved zero by ``zerotest``; ``full=True`` gives it the larger budget of ``fullSimplify``. Assumptions accepts native predicates, strings or Assumptions. |
| `full` | bool | `False` | ``moves`` (default True) runs the second stage (wolfsymb.simpsearch): rule-database moves at any subexpression inside a bounded best-first search, and cancellation of sum terms proved zero by ``zerotest``; ``full=True`` gives it the larger budget of ``fullSimplify``. Assumptions accepts native predicates, strings or Assumptions. |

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

- Bounded best-first search over moves with a leaf-count cost and zero-proof acceptance: see J. Carette,
  *Understanding expression simplification*, ISSAC 2004, [doi:10.1145/1005285.1005304](https://doi.org/10.1145/1005285.1005304).
- Saturation move and extraction by cost: M. Willsey et al., *egg: Fast and Extensible Equality Saturation*, POPL 2021,
  [doi:10.1145/3434304](https://doi.org/10.1145/3434304); conditional rewrites with analysis-proved side conditions:
  Y. Zhang et al., *Better Together: Unifying Datalog and Equality Saturation*, PLDI 2023,
  [doi:10.1145/3591239](https://doi.org/10.1145/3591239). A full e-graph is not used; the bounded search was measured to be enough.
- Exact zero tests for the cancellation step: F. Johansson, *Calcium: computing in exact real and complex fields*, ISSAC 2021,
  [doi:10.1145/3452143.3465513](https://doi.org/10.1145/3452143.3465513).
- Trigonometric moves and readable forms: H. Fu, X. Zhong, Z. Zeng, *Automated and readable simplification of trigonometric
  expressions*, Math. Comput. Modelling 44 (2006), [doi:10.1016/j.mcm.2006.01.002](https://doi.org/10.1016/j.mcm.2006.01.002).
- Weight-2 polylogarithm functional equations: L. Lewin, *Polylogarithms and Associated Functions*, North-Holland 1981;
  D. Zagier, *The dilogarithm function*, in Frontiers in Number Theory, Physics and Geometry II, Springer 2007.
- Contiguous (three-term) relations reduced to a two-function basis: DLMF 10.6.1, 10.29.1, 25.11.3, 5.15.1.

## Related functions

[`default_actions`](default_actions.md) · [`apply_action`](apply_action.md) · [`measure`](measure.md) · [`merge_terms`](merge_terms.md) · [`apply_op`](apply_op.md) · [`leaf_count`](leaf_count.md) · [`Budget`](Budget-class.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
