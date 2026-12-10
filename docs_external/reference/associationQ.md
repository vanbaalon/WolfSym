# associationQ

> `associationQ(e)`  
> true when e is an association.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `AssociationQ[e]`.

## Examples

### Basic examples

```ws
a := association(x -> 1, y -> 2)
associationQ(a)
associationQ({x -> 1})
```
```text
true
false
```

## Related functions

[`association`](association.md)

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)
