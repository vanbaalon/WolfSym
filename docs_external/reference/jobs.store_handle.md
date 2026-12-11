# jobs.store_handle

> `store_handle(value)`  
> store an Expr content-addressed; returns 'ex:<sha256>'.

*Module:* `wolfsymb.jobs`

## Examples

### Basic examples

```python
from wolfsymb import api
jobs.store_handle(api.parse('x + 1'))[:11]
```
```text
= ex:4162c2c4
```

## Related functions

[`jobs.value_of`](jobs.value_of.md)

## Guides

[Jobs, handles and derivation checks](guide-jobs.md)
