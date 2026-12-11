# ccEquations

> `ccEquations("CCSD")`  
> list(energy, singles residual, doubles residual) in a script; ccEquations("CCD") gives list(energy, doubles residual).

*Module:* `wolfsymb.script`

## Details

- The expressions of `manybody.cc_equations`.

## Examples

### Basic examples

```ws
first(ccEquations("CCSD"))
```
```text
t1(a, i) * t1(b, j) * v(i, j, a, b) / 2 + f(i, a) * t1(a, i) + t2(a, b, i, j) * v(i, j, a, b) / 4
```

## Related functions

[`manybody.cc_equations`](manybody.cc_equations.md)

## Guides

[Coupled-cluster equations (Wick's theorem)](guide-manybody.md)
