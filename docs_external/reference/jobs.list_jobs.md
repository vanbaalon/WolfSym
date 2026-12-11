# jobs.list_jobs

> `list_jobs(limit=50)`  
> the jobs, newest first, with state and progress.

*Module:* `wolfsymb.jobs`

## Examples

### Basic examples

```python
[x['state'] for x in jobs.list_jobs()]
```
```text
= ['succeeded']
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `limit` | int | `50` |  |

## Guides

[Jobs, handles and derivation checks](guide-jobs.md)
