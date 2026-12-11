# jobs.result

> `result(job, wait_seconds=0.0)`  
> records, values with handles and summary of a finished job, or its partial result.

*Module:* `wolfsymb.jobs`

## Examples

### Basic examples

```python
r = jobs.result(job)
[(v['name'], v['output']) for v in r['values']]
```
```text
= [('r', 'a^4 + 4*a^3*b + 6*a^2*b^2 + 4*a*b^3 + b^4'), ('s', '(a + b)^4')]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `wait_seconds` | float | `0.0` |  |

## Related functions

[`jobs.status`](jobs.status.md) · [`guardrails.handoff`](guardrails.handoff.md)

## Guides

[Jobs, handles and derivation checks](guide-jobs.md)
