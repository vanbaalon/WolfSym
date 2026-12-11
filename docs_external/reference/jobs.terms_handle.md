# jobs.terms_handle

> `terms_handle(handle, offset=0, limit=20, max_chars=2000)`  
> a page of the terms of a stored sum.

*Module:* `wolfsymb.jobs`

## Examples

### Basic examples

```python
jobs.terms_handle(jobs.result(job)['values'][0]['handle'], 0, 2)
```
```text
= {'total': 5, 'offset': 0, 'items': ['a^4', '4*a^3*b']}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `offset` | int | `0` |  |
| `limit` | int | `20` |  |
| `max_chars` | int | `2000` |  |

## Guides

[Jobs, handles and derivation checks](guide-jobs.md)
