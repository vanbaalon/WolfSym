# eliminate

> `eliminate(eqs, vars)`  
> the equations implied by eqs that do not contain the variables vars.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Eliminate[eqns, vars]`. From a lexicographic Groebner basis with the eliminated variables first: the basis elements free of them, as equations `g = 0` (one equation, or a list).

## Examples

### Basic examples

```ws
eliminate({x = y + 1, y = z^2}, y)
eliminate({x = t^2, y = t^3}, t)
```
```text
x - z^2 - 1 = 0
x^3 - y^2 = 0
```

## Related functions

[`groebner_basis`](groebner_basis.md) · [`solve`](solve.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
