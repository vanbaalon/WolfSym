# hypergeom.Plan

> `Plan`  
> an evaluation plan from hyper_plan: the chosen route, the candidates with status and reason, cost and condition estimates; explain(), execute(digits), replay(), to_dict().

*Module:* `wolfsymb.hypergeom`

## Details

- `method` (the chosen edge), `nodes`/`edges` (the route), `candidates` (each with `method`, `status` - chosen, pruned, rejected, not_applicable - and `reason`), `estimated_cost` (microseconds, a deterministic model), `predicted_condition`, `trust`, `status` ('ok' or 'no_certified_method'), `cached` (the method came from the plan cache).
- Parameter-shift plans also carry `anchor`, `anchor_shift`, `direction` (forward, backward_miller, olver, boundary_value, fallback), `avoids_parameter_poles` and `anchor_satisfies(condition)`.
- `execute(digits)` runs the route and returns a HyperResult (NoCertifiedMethod when the status is 'no_certified_method'); `replay()` runs it again at the recorded digits; `to_dict()` is a JSON-able record; plans are deterministic functions of the input and the options.

## Examples

### Basic examples

```python
p = hyper_plan(hypergeometric2F1(R(1, 3), R(1, 2), R(3, 4), 3 + I))
p.method, p.status, p.trust
```
```text
= ('arb_direct', 'ok', 'numerically_enclosed')
```

```python
[(c.method, c.status) for c in p.candidates][:4]
```
```text
= [('arb_direct', 'chosen'), ('special_case', 'pruned'), ('transformation', 'pruned'), ('connection_value', 'not_applicable')]
```

```python
p.execute(20).value
```
```text
= 0.7125828224920944015556834 + 0.5270641107514945491503021*I
```

### Options

```python
# plans are built by hyper_plan; the constructor takes the same fields
q = Plan(p.target, p.spec, p.digits, p.goal, p.requested_method, p.allow, p.certified, p.path,
         p.anchor_request, p.candidates, p.chosen, warnings=p.warnings, cached=p.cached,
         signature=p.signature, prefactor=None)
q.method, q.signature[:5]
```
```text
= ('arb_direct', ('pfq', 2, 1, False, 'annulus:1/z'))
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `warnings` |  | `'()'` | message codes attached while planning |
| `cached` |  | `False` | True when the method came from the plan cache (cache=True) |
| `signature` |  | `None` | the cache key: kind, region of the argument, integer-difference flags and options |
| `prefactor` |  | `None` | accepted for compatibility and ignored |

## Related functions

[`hypergeom.hyper_plan`](hypergeom.hyper_plan.md) · [`hyper_eval`](hyper_eval.md) · [`hypergeom.HyperResult`](hypergeom.HyperResult.md)

## Guides

[Hypergeometric functions](guide-hypergeometric.md)
