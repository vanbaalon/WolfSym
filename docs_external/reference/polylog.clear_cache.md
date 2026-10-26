# polylog.clear_cache

> `polylog.clear_cache()`  
> forgets the cached MZV values.

*Module:* `wolfsymb.polylog`

## Details

- The MZV evaluators cache values by word and precision; the cache is shared by the process and lives until this call (or exit).
- Only needed to bound memory in long runs, or to time cold evaluations.

## Examples

### Basic examples

```python
polylog.clear_cache()
```

## Related functions

[`polylog.mzv`](polylog.mzv.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
