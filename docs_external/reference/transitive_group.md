# transitive_group

> `transitive_group(n, k)`  
> the transitive group TransitiveGroup(n, k) of degree n <= 11 (LMFDB numbering).

*Module:* `wolfsymb.galois`

## Examples

### Basic examples

```python
g = transitive_group(5, 3)
g.name, g.order, g.solvable
```
```text
= ('F20', 20, True)
```

```ws
transitiveGroup(4, 3)
```
```text
TransitiveGroup(4, 3)
```

### Scope

```python
g = transitive_group(11, 6)
g.name, g.order, g.solvable
```
```text
= ('M(11)', 7920, False)
```

```python
[transitive_group(8, k).name for k in (1, 25, 37, 48)]
```
```text
= ['C(8)=8', 'E(8):7=F_56(8)', 'L(8)=PSL(2,7)', 'E(8):L_7=AL(8)']
```

## Algorithms and credits

- Frobenius cycle types modulo primes (Chebotarev density) as a filter on the candidate groups.
- Relative resolvents: R. P. Stauduhar, *The determination of Galois groups*, Math. Comp. 27 (1973); L. Soicher and
  J. McKay, *Computing Galois groups over the rationals*, J. Number Theory 20 (1985); K. Geissler and J. Klüners,
  *Galois group computation for rational polynomials*, J. Symbolic Comput. 30 (2000); Tschirnhaus transformations
  as in H. Cohen, *A Course in Computational Algebraic Number Theory*, GTM 138, §6.3.
- Degree 8 to 11: descent through maximal transitive subgroups with relative invariants, p-adic roots and short
  cosets: C. Fieker and J. Klüners, *Computation of Galois groups of rational polynomials*, LMS J. Comput. Math. 17
  (2014) 141–158.
- Transitive groups and their numbering: G. Butler and J. McKay, *The transitive groups of degree up to eleven*,
  Comm. Algebra 11 (1983); numbering as in GAP and the LMFDB. The tables of degree 8 to 11 are constructed by
  `tools/make_transitive_groups.py` (subgroups of wreath products and primitive groups, cyclic extension after
  J. Neubüser, 1960) and matched to the LMFDB numbering by a conjugacy test. Reimplemented; no PARI or GAP code
  or data is used.

## Related functions

[`galois_group`](galois_group.md)

## Guides

[Algebraic numbers and root objects](guide-algebraic-numbers.md)
