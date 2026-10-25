# comm

> `comm(a, b)`  
> the commutator a b - b a of algebra elements or operators; a symbolic comm(a, b) for plain expressions.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Commutator[a, b]` (with NonCommutativeMultiply). For elements of an `algebra(...)` the product is reduced by the defining relations, so `comm(P, Q)` gives the relation's value. For operators built with `op(...)` it is the operator a b - b a.
- For ordinary commuting expressions `comm(a, b)` stays as an unevaluated call; it is what relations of an algebra are written with, e.g. `comm(P, Q) = I`.

## Examples

### Basic examples

```ws
algebra({P, Q}, {comm(P, Q) = I})
comm(P, Q)
comm(Q, P)
```
```text
I
-I
```

### Scope

```ws
comm(a, b)
algebra({A, B, C}, {comm(A, B) = C, comm(A, C) = 0, comm(B, C) = 0})
comm(A, B^2)
```
```text
comm(a, b)
2*B**C
```

## Related functions

[`anticomm`](anticomm.md) · [`commutator`](commutator.md) · [`algebra`](algebra.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
