# deleteDuplicatesBy

> `deleteDuplicatesBy(l, f)`  
> l without the elements whose f-value appeared earlier.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `DeleteDuplicatesBy[list, f]`; the first element of each class is kept.

## Examples

### Basic examples

```ws
deleteDuplicatesBy({1, 2, 3, 4}, k |-> mod(k, 2))
```
```text
{1, 2}
```

## Related functions

[`deleteDuplicates`](deleteDuplicates.md)

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)
