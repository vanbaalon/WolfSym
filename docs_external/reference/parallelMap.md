# parallelMap

> `parallelMap(f, list)`  
> map(f, list) in worker processes.

*Module:* `wolfsymb.script`

## Examples

### Basic examples

```ws
parallelMap(n |-> n^2 + 1, list(1, 2, 3, 4))
```
```text
{2, 5, 10, 17}
```

## Related functions

[`map`](map.md) · [`parallelTable`](parallelTable.md)

## Guides

[Parallel tables, sums and maps](guide-parallel.md)
