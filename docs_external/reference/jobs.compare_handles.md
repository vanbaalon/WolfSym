# jobs.compare_handles

> `compare_handles(a, b, limit=20)`  
> terms only in a, only in b, and whether a − b is zero (certified, or with a witness).

*Module:* `wolfsymb.jobs`

## Examples

### Basic examples

```python
v = jobs.result(job)['values']
jobs.compare_handles(v[0]['handle'], v[1]['handle'])['equal']
```
```text
= True
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `limit` | int | `20` |  |

## Guides

[Jobs, handles and derivation checks](guide-jobs.md)
