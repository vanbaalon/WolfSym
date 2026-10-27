# cad.resolve_real

> `cad.resolve_real(formula, prefix, free=None)`  
> eliminate the quantifier prefix [("exists" or "forAll", variables), ...] (outermost first) over the reals.

*Module:* `wolfsymb.cad`

## Details

- Mathematica: `Resolve[ForAll[x, Exists[y, f]], Reals]`. Partial CAD: quantified levels are lifted lazily and a stack stops at the first witness (exists) or counterexample (forAll).

## Examples

### Basic examples

```python
cad.resolve_real(parse('a*x^2 + b*x + c > 0'), [('forAll', [x])], free=[a, b, c])
```
```text
= eq(0, a) && eq(0, b) && 0 < c || 0 < a && b^2 / (4 * a) < c
```

```python
cad.resolve_real(parse('eq(x^2 + a*x + 1, 0)'), exists=[x], free=[a])
```
```text
= 2 <= a || a <= -2
```

```python
cad.resolve_real(parse('x^2 + a*x + b >= 0'), forall=[x], free=[a, b])
```
```text
= a^2 / 4 <= b
```

```python
cad.resolve_real(parse('x*y^2 >= 0'), [('exists', [x]), ('forAll', [y])])
```
```text
= true
```

```ws
resolve(x^2 + a*x + 1 = 0, {{"exists", {x}}})
```
```text
2 <= a || a <= -2
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `exists` |  | `'()'` | alternative to prefix: variables bound by exists |
| `forall` |  | `'()'` | variables bound by forAll |
| `free` |  | `None` | free variables of the answer, outermost first (default: sorted) |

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

[`cad.reduce_real`](cad.reduce_real.md) · [`cad.find_instance_real`](cad.find_instance_real.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
