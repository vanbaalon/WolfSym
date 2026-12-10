# findIntegerNullVector

> `findIntegerNullVector({x1, ..., xn})`  
> integers a, not all 0, with a.x = 0 to the precision of x.
>
> `findIntegerNullVector(xs, d)`  
> only a vector of Euclidean norm at most d.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `FindIntegerNullVector[list]`. The relation is found by LLL (FLINT, in C++) on the lattice scaled by 10^(digits - 2); numerical values carry their precision, exact values are evaluated to 60 digits. The result is primitive and its last non-zero entry is positive. No relation raises E_UNSUPPORTED_DOMAIN.

## Examples

### Basic examples

```ws
findIntegerNullVector({sqrt(2), sqrt(8)})
findIntegerNullVector({zeta(3), 1/3 zeta(3) + 2 pi^2, pi^2})
```
```text
{-2, 1}
{1, -3, 6}
```

## Related functions

[`rationalize`](rationalize.md)

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)
