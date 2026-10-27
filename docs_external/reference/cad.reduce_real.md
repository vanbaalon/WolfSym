# cad.reduce_real

> `cad.reduce_real(formula, vars, exists=(), forall=(), free=None)`  
> a quantifier-free formula in the variables vars (or free) equivalent to the formula over the reals, after eliminating exists/forall.

*Module:* `wolfsymb.cad`

## Details

- Multivariate counterpart of `reduce_real` (one variable, physics roadmap Stage 9); that function is the one exported at top level.

## Examples

### Basic examples

```python
cad.reduce_real(parse('x^2 + y^2 < 1 && x + y > 1'), [x, y])
```
```text
= 0 < x && x < 1 && y < sqrt(1 - x^2) && 1 - x < y
```

```python
cad.reduce_real(parse('x^2 + y^2 < 1 && y > x'), [x], exists=[y])
```
```text
= -1 < x && x < sqrt(2) / 2
```

```python
cad.reduce_real(parse('x^2 + y^2 >= 2*a*x*y'), [a], forall=[x, y], free=[a])
```
```text
= -1 <= a && a <= 1
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `exists` |  | `'()'` | variables bound by an existential quantifier (eliminated) |
| `forall` |  | `'()'` | variables bound by a universal quantifier (eliminated) |
| `free` |  | `None` | the variables of the answer, outermost first (default: vars) |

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

[`cad.resolve_real`](cad.resolve_real.md) · [`cad.cylindrical_decomposition`](cad.cylindrical_decomposition.md) · [`reduce_real`](reduce_real.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
