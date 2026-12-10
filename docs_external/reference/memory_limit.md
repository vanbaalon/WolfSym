# memory_limit

> `with memory_limit(max_bytes): ...`  
> stops the enclosed calculation with MemoryBudgetExceeded when this process's resident memory exceeds max_bytes.
>
> `memory_limit(max_bytes, interval=0.01)`  
> sets how often (seconds) the watchdog reads the resident memory.

*Module:* `wolfsymb`

## Details

- A soft guard: a watchdog thread reads the resident memory and, above the limit, aborts the calculation as `abort()` would. The calculation stops at its next cooperative check and the scope raises `errors.MemoryBudgetExceeded` (E_BUDGET_MEMORY, with `data` resident_bytes and max_bytes), instead of the operating system killing the process.
- The limit is on the whole process, including data held before the scope; set it relative to `resident_memory()`. Memory can overshoot by what is allocated within one interval.
- A single FLINT call (one large elimination) finishes before it can stop, so size such calls in advance: the exact matrix routines check a `max_bytes=` estimate before eliminating.
- Raises E_UNSUPPORTED_DOMAIN where the platform does not report resident memory (macOS and Linux do).

## Examples

### Basic examples

```python
with memory_limit(resident_memory() + 2**30):
    r = matrix_rank([[1, 2], [3, 4]])
r
```
```text
= 2
```

```python
with memory_limit(resident_memory() + 2**30, interval=0.05):
    r = expand((x + y)**5)
r
```
```text
= x^5 + 5 * x^4 * y + 10 * x^3 * y^2 + 10 * x^2 * y^3 + 5 * x * y^4 + y^5
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `interval` | float | `0.01` | A watchdog thread reads the resident memory every ``interval`` seconds; above ``max_bytes`` it aborts the calculation as abort() would, at its next cooperative check, and the scope raises ``errors.MemoryBudgetExceeded`` instead of the OS killing the process. |

## Related functions

[`resident_memory`](resident_memory.md) · [`time_limit`](time_limit.md) · [`abort`](abort.md) · [`errors`](errors.md)
