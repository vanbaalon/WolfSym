# jobs.describe_handle

> `describe_handle(handle, preview=300)`  
> type, size, terms and a preview of a stored value.

*Module:* `wolfsymb.jobs`

## Examples

### Basic examples

```python
d = jobs.describe_handle(jobs.result(job)['values'][0]['handle'])
d['terms']
```
```text
= 5
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `preview` | int | `300` |  |

## Guides

[Jobs, handles and derivation checks](guide-jobs.md)
