# cad.decompose

> `cad.decompose(formula, vars, equational=True)`  
> the CAD itself: a list of `Cell` objects with exact sample points and truth values.

*Module:* `wolfsymb.cad`

## Details

- A `Cell` has `index` (Collins index, odd = sector, even = section), `dimension`, `sample` (exact values), `levels` (`Level` objects with `Bound`s: the index-th real root of a projection polynomial), `truth`, and `condition(vars)`. This is the interface for the roadmap's Stage-9 `reduce`/`findInstance` in several variables.

## Examples

### Basic examples

```python
cells = cad.decompose(parse('x^2 + y^2 < 1'), [x, y])
len(cells), [cl.sample for cl in cells if cl.truth]
```
```text
= (13, [(0, 0)])
```

```python
cad.decompose(parse('x^2 + y^2 < 1'), [x, y], equational=False)[0].index
```
```text
= (1, 1)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `equational` |  | `True` | use an equation of a conjunction as an equational constraint (smaller projection) |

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

[`cad.cylindrical_decomposition`](cad.cylindrical_decomposition.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
