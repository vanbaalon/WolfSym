# cad.solve_always

> `cad.solve_always(equations, vars, params=None)`  
> the parameter values for which the equations hold identically in vars (all coefficients vanish).

*Module:* `wolfsymb.cad`

## Examples

### Basic examples

```python
cad.solve_always([parse('a*x + b - 2*x - 3')], [x])
```
```text
= [{a: 2, b: 3}]
```

```python
cad.solve_always([parse('a*x^2 + b*x + c')], [x], params=[a, b, c])
```
```text
= [{a: 0, b: 0, c: 0}]
```

```ws
solveAlways(a*x + b = 2*x + 3, {x})
```
```text
{{a: 2, b: 3}}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `params` |  | `None` | the parameters to solve for (default: the other symbols) |

## Returns

list of dicts parameter -> value (over the complexes, as Mathematica)

## Algorithms and credits

- Projection: S. McCallum, *An improved projection operation for cylindrical algebraic decomposition*, 1988 and 1998,
  with the coefficient chains of C. W. Brown, *Improved projection for cylindrical algebraic decomposition*,
  J. Symbolic Comput. 32 (2001); equational constraints: S. McCallum, *On projection in CAD-based quantifier
  elimination with equational constraints*, ISSAC 1999.
- Lifting with exact sample points: rationals and FLINT `qqbar` algebraic numbers (F. Johansson, *Calcium*, ISSAC 2021);
  over algebraic points the norm Res_t(h(t), g(t, u)) (B. M. Trager, ISSAC 1976) gives the candidate roots, decided by
  ball arithmetic over the conjugates of the primitive element with an exact fallback.
- Quantifier elimination: G. E. Collins, *Quantifier elimination for real closed fields by cylindrical algebraic
  decomposition*, LNCS 33, 1975; G. E. Collins and H. Hong, *Partial cylindrical algebraic decomposition for
  quantifier elimination*, J. Symbolic Comput. 12 (1991).
- Reimplemented from the papers; no QEPCAD, Redlog or SyNRAC code is used.

## Related functions

[`solve`](solve.md) · [`coefficients`](coefficients.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
