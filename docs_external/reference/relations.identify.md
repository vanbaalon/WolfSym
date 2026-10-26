# relations.identify

> `identify(x, basis, digits=100)`  
> x as a rational combination of the basis: (expression, relation, proof).

*Module:* `wolfsymb.relations`

## Details

- Finds an integer relation between x and the basis (LLL by default, `method='pslq'` for PSLQ) and solves it for x; returns (expression, Relation, Proof).
- The expression is a numerical candidate unless `Proof.status == 'proved'` (the relation was proved exactly by `prove_relation`, e.g. by zeta_reduce).
- `integrate` uses the same machinery for definite integrals it identifies numerically (message W_IDENTIFIED).

## Examples

### Basic examples

```python
identify(zeta(4, 2), [zeta(3)**2, pi**6], digits=60)[0]
```
```text
= zeta(3)^2 - 4 * pi^6 / 2835
```

```python
identify(mzv(-2, 1), [zeta(3)], digits=40)[2].status
```
```text
= proved
```

### Options

```python
identify(pi**2/6, [zeta(2)], digits=40, max_coeff=100, method='lll')
```
```text
= (zeta(2), Relation(status='candidate', coefficients=[1, -1], digits=40, check_digits=70, residual_log10=-88.50281872521047, method='lll'), Proof(status='proved', method='zeta_reduce', residual=None))
```

```python
identify(pi**2/6, [zeta(2)], digits=40, method='pslq')
```
```text
= (zeta(2), Relation(status='candidate', coefficients=[1, -1], digits=40, check_digits=70, residual_log10=-79.90499394420227, method='pslq'), Proof(status='proved', method='zeta_reduce', residual=None))
```

### Possible issues

zeta(5, 3) is irreducible: no relation is found with zeta(3) zeta(5) and pi^8


```python
identify(zeta(5, 3), [zeta(3)*zeta(5), pi**8], digits=80)[1].status
```
```text
= not_found
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` | int | `100` | correct significant digits of numerical results |
| `max_coeff` | int | `1000000000000` | Bound on the absolute value of the integer coefficients of the underlying relation among x and the basis (default 10**12), which limits the numerators and denominators of the rational coefficients returned. |
| `method` | str | `'lll'` | Integer-relation algorithm: 'lll' (default, FLINT lattice reduction, real or complex values) or 'pslq' (mpmath, real values only); any other string raises ValueError. |

## Algorithms and credits

- PSLQ: H. R. P. Ferguson, D. H. Bailey, S. Arno, Math. Comp. 68 (1999); D. H. Bailey, J. M. Borwein,
  *PSLQ: an algorithm to discover integer relations* (2009). Implementation: mpmath.
- LLL: A. K. Lenstra, H. W. Lenstra, L. Lovász, Math. Ann. 261 (1982); implementation: FLINT `fmpz_lll`.
- Trust levels follow the WolfSymb MZV/LLL/HPL algorithms survey (2026): a candidate is never a proof;
  a ball excluding zero is a disproof.

## Related functions

[`relations.find_integer_relation`](relations.find_integer_relation.md) · [`relations.prove_relation`](relations.prove_relation.md) · [`zeta_reduce`](zeta_reduce.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
