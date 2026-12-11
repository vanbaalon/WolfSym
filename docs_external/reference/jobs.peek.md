# jobs.peek

> `peek(job, limit=10)`  
> the valid partial result now: completed values (summaries, handles), the running statement, kernel progress (op, unit, done, total, partial size).

*Module:* `wolfsymb.jobs`

## Examples

### Basic examples

```python
[v['name'] for v in jobs.peek(job)['values']]
```
```text
= ['r', 's']
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `limit` | int | `10` |  |

## Related functions

[`jobs.status`](jobs.status.md) · [`jobs.describe_handle`](jobs.describe_handle.md)

## Guides

[Jobs, handles and derivation checks](guide-jobs.md)
