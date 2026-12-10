# associationThread

> `associationThread(keys, values)`  
> the association k_i -> v_i.
>
> `associationThread(keys -> values)`  
> the same.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `AssociationThread`. The two lists must have the same length.

## Examples

### Basic examples

```ws
associationThread({p, q}, {1, 2})
associationThread({u, v} -> {3, 4})
```
```text
<|p -> 1, q -> 2|>
<|u -> 3, v -> 4|>
```

## Related functions

[`association`](association.md)

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)
