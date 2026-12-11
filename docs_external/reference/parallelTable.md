# parallelTable

> `parallelTable[k : a .. b](body)`  
> the table of body over k, evaluated in worker processes (over a list: `parallelTable[k : list](body)`).

*Module:* `wolfsymb.script`

## Details

- The same values, in the same order, as `table[k : a .. b](body)`.
- Memo values stored by the bodies (`setCase`, Mathematica's `f[n] = ...`) reach the session.

## Examples

### Basic examples

```ws
sq(n) := expand((x + n)^3)
parallelTable[n : 1 .. 4](sq(n))
```
```text
{x^3 + 3 * x^2 + 3 * x + 1, x^3 + 6 * x^2 + 12 * x + 8, x^3 + 9 * x^2 + 27 * x + 27, x^3 + 12 * x^2 + 48 * x + 64}
```

## Related functions

[`table`](table.md) · [`parallelSum`](parallelSum.md) · [`parallelMap`](parallelMap.md)

## Guides

[Parallel tables, sums and maps](guide-parallel.md)
