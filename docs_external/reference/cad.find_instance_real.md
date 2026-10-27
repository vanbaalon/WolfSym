# cad.find_instance_real

> `cad.find_instance_real(formula, vars, n=1)`  
> up to n exact real points satisfying the formula; [] proves there is none.

*Module:* `wolfsymb.cad`

## Details

- Full-dimensional cells are tried first, so rational witnesses are preferred.

## Examples

### Basic examples

```python
cad.find_instance_real(parse('eq(x^2 + y^2, 1) && x*y > 1/4'), [x, y])
```
```text
= [{x: -1/2, y: -sqrt(3) / 2}]
```

```python
cad.find_instance_real(parse('x^2 + y^2 < 0'), [x, y])
```
```text
= []
```

```python
cad.find_instance_real(parse('x^2 + y^2 < 1'), [x, y], n=3)
```
```text
= [{x: 0, y: 0}, {x: 0, y: 1/2}, {x: 0, y: 3/4}]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `n` |  | `1` | Up to ``n`` witnesses ``{var: exact value}`` of the formula over the reals (lazy search; sector cells, hence rational coordinates, are tried first). |

## Returns

list of dicts {var: exact value} (rationals, radicals or root objects)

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

[`cad.reduce_real`](cad.reduce_real.md) · [`find_instance`](find_instance.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
