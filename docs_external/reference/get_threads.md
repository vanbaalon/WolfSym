# get_threads

> `get_threads()`  
> the current number of worker threads.

*Module:* `wolfsymb`

## Details

- The value set by `set_threads(n)`; by default min(hardware threads, 4).
- Results never depend on it (see `set_threads`), so it is safe to save, change and restore.

## Examples

### Basic examples

```python
get_threads() >= 1
```
```text
= True
```

## Related functions

[`set_threads`](set_threads.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
