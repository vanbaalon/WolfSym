# jobs.value_of

> `value_of(handle)`  
> the Expr stored under a handle or a unique prefix of 8 or more hex digits.

*Module:* `wolfsymb.jobs`

## Examples

### Basic examples

```python
h = jobs.result(job)['values'][1]['handle']
jobs.value_of(h[:12])
```
```text
= (a + b)^4
```

## Guides

[Jobs, handles and derivation checks](guide-jobs.md)
