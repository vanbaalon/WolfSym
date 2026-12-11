# jobs.status

> `status(job)`  
> the state: state, done, total, used_seconds, budget, statement, alerts, rss_mb, checkpoint; a job whose worker died is failed with resumable: True.

*Module:* `wolfsymb.jobs`

## Examples

### Basic examples

```python
s = jobs.status(job)
s['state'], s['done'], s['total']
```
```text
= ('succeeded', 2, 2)
```

## Related functions

[`jobs.events`](jobs.events.md) · [`jobs.peek`](jobs.peek.md)

## Guides

[Jobs, handles and derivation checks](guide-jobs.md)
