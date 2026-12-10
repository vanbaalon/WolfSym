# keySelect

> `keySelect(a, crit)`  
> the association of the entries whose key satisfies crit.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `KeySelect[assoc, crit]`.

## Examples

### Basic examples

```ws
a := association(x -> 1, y -> 2)
keySelect(a, k |-> k = x)
```
```text
<|x -> 1|>
```

## Related functions

[`select`](select.md) · [`association`](association.md)

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)
