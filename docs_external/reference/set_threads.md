# set_threads

> `set_threads(n)`  
> the number of worker threads used by the parallel kernels (1 ≤ n ≤ 1024).

*Module:* `wolfsymb`

## Details

- The default is min(hardware threads, 4). Results are byte-identical for every thread count; only speed changes.
- Parallel kernels: expansion of sums with at least 64 terms, large algebra products, Jacobians with at least 10^5 entries, MZV reduction across primes, compiled batch evaluation. Operations with little work per term (`substitute`, `diff`) stay serial.
- Python threads calling the kernel concurrently are independent of this setting (the GIL is released by long kernel calls).
- Mathematica: `$ProcessorCount`-based parallelism has no direct equivalent.

## Examples

### Basic examples

```python
old = get_threads()
set_threads(1)
a = serialize(expand((x + y + z + 1)**12))
set_threads(old)
b = serialize(expand((x + y + z + 1)**12))
a == b
```
```text
= True
```

### Possible issues

```python
# raises
set_threads(0)
```
```text
! UnsupportedDomainError: set_threads: n must be between 1 and 1024
```

## Related functions

[`get_threads`](get_threads.md) · [`time_limit`](time_limit.md) · [`serialize`](serialize.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
