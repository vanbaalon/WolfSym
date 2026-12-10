# resident_memory

> `resident_memory()`  
> the current resident memory of this process in bytes, or -1 where the platform does not report it.

*Module:* `wolfsymb`

## Details

- Current, not peak (the peak is `resource.getrusage(resource.RUSAGE_SELF).ru_maxrss`). Read from the kernel's task information on macOS and /proc/self/statm on Linux.

## Examples

### Basic examples

```python
resident_memory() > 0
```
```text
= True
```

## Related functions

[`memory_limit`](memory_limit.md)
