# anticomm

> `anticomm(a, b)`  
> the anticommutator a b + b a of algebra elements or operators; symbolic for plain expressions.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `AntiCommutator[a, b]`. Same rules as `comm`: reduced by the relations for generators of an `algebra(...)`, unevaluated `anticomm(a, b)` for commuting expressions.

## Examples

### Basic examples

```ws
algebra({P, Q}, {comm(P, Q) = I})
anticomm(P, Q)
```
```text
2*P**Q - I
```

### Scope

```ws
anticomm(a, b)
algebra({P, Q}, {comm(P, Q) = I})
anticomm(P, P)
```
```text
anticomm(a, b)
2*P^2
```

## Related functions

[`comm`](comm.md) · [`anticommutator`](anticommutator.md) · [`algebra`](algebra.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
