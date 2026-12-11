# parallelSum

> `parallelSum[k : a .. b](body)`  
> the sum of body over k, the terms in worker processes.

*Module:* `wolfsymb.script`

## Details

- Each worker sums its chunk; the partial sums are added in the session.

## Examples

### Basic examples

```ws
parallelSum[k : 1 .. 100](k^3)
```
```text
25502500
```

## Related functions

[`sum`](sum.md) · [`parallelTable`](parallelTable.md)

## Guides

[Parallel tables, sums and maps](guide-parallel.md)
