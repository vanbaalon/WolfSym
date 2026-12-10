# takeWhile

> `takeWhile(l, crit)`  
> the longest initial run of elements satisfying crit.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `TakeWhile[list, crit]`.

## Examples

### Basic examples

```ws
takeWhile({0, 0, 1, 0}, k |-> k = 0)
```
```text
{0, 0}
```

## Related functions

[`lengthWhile`](lengthWhile.md) · [`select`](select.md)

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)
