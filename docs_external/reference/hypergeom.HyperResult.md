# hypergeom.HyperResult

> `HyperResult`  
> the result of hyper_eval: value, trust, plan, digits, sheet, path, warnings, enclosure, relation, method, crosscheck.

*Module:* `wolfsymb.hypergeom`

## Details

- `value`: a Ball (certified enclosure), or an exact Expr when the expression folds to a number; `enclosure`: the exact complex ball behind the Ball; `digits`: the requested digits.
- `trust`: 'symbolically_certified' (exact fold), 'numerically_enclosed' (certified ball) or 'heuristic' (only with certified=False; warning W_HEURISTIC). `warnings` lists message codes (W_HEURISTIC, W_NEAR_SINGULAR).
- `plan`: a hypergeom.Plan (planned heads) or an EvalPlan (exact folds, head-free expressions, germs); both have `explain()`. `method` names the route, `sheet` is 'principal' or the sheet of the given path, `relation` the exact identity used (goal='symbolic_relation'), `crosscheck` the independent checks (crosscheck=True).
- Comparisons: `equals_exact(v)`, `agrees_with(other, digits)` (balls agree to digits), `overlaps(other)`.

## Examples

### Basic examples

```python
r = hyper_eval(hypergeometric2F1(R(1, 3), R(1, 2), R(1, 5), z), z=3, digits=20)
r.value, r.trust, r.method, r.sheet
```
```text
= (Ball(real='-0.7327579681305328594880021', imag='-0.6751666903223851023190615', radius=1.01e-25, certified=True), 'numerically_enclosed', 'arb_direct', 'principal')
```

```python
r.agrees_with(hyper_eval(hypergeometric2F1(R(1, 3), R(1, 2), R(1, 5), 3), digits=25), 18)
```
```text
= True
```

```python
# an exact fold: z = 0 gives 1, symbolically certified, with an EvalPlan
r0 = hyper_eval(hypergeometric2F1(a, b, c, 0))
r0.value, r0.trust, type(r0.plan).__name__
```
```text
= (1, 'symbolically_certified', 'EvalPlan')
```

### Options

```python
# the fields are filled by hyper_eval; dataclasses.replace makes a modified copy
import dataclasses
r2 = dataclasses.replace(r, sheet=r.sheet, path=r.path, warnings=list(r.warnings), exact=r.exact,
                         enclosure=r.enclosure, relation=r.relation, method=r.method,
                         crosscheck=dict(r.crosscheck))
r2.value == r.value, r2.enclosure is r.enclosure
```
```text
= (True, True)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `sheet` | str | `'principal'` | 'principal' or the sheet (homotopy class) of the given path |
| `path` | object | `None` | the continuation path when one was given (None otherwise) |
| `warnings` | list | `'<factory>'` | message codes raised on the way (W_HEURISTIC, W_NEAR_SINGULAR, W_PRECISION) |
| `exact` | object | `None` | the exact value when the expression folded to a number (None otherwise) |
| `enclosure` | object | `None` | the exact complex ball (CBall) behind `value` |
| `relation` | object | `None` | the exact identity used by the route, when it has one (goal='symbolic_relation') |
| `method` | str | `''` | the route that produced the value (arb_direct, transport, parameter_shifts, ...) |
| `crosscheck` | dict | `'<factory>'` | results of the independent checks requested with crosscheck=True |

## Related functions

[`hyper_eval`](hyper_eval.md) · [`hypergeom.Plan`](hypergeom.Plan.md) · [`Ball`](Ball.md)

## Guides

[Hypergeometric functions](guide-hypergeometric.md)
