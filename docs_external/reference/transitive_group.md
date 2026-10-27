# transitive_group

> `transitive_group(n, k)`  
> the transitive group TransitiveGroup(n, k) of degree n <= 7.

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

## Algorithms and credits

- Frobenius cycle types modulo primes (Chebotarev density) as a filter on the candidate groups.
- Relative resolvents: R. P. Stauduhar, *The determination of Galois groups*, Math. Comp. 27 (1973); L. Soicher and
  J. McKay, *Computing Galois groups over the rationals*, J. Number Theory 20 (1985); K. Geissler and J. Klüners,
  *Galois group computation for rational polynomials*, J. Symbolic Comput. 30 (2000); Tschirnhaus transformations
  as in H. Cohen, *A Course in Computational Algebraic Number Theory*, GTM 138, §6.3.
- Transitive groups of degree <= 7 and their numbering: G. Butler and J. McKay, *The transitive groups of degree up to
  eleven*, Comm. Algebra 11 (1983); numbering as in GAP and the LMFDB. Reimplemented; no PARI or GAP code is used.

## Related functions

[`galois_group`](galois_group.md)

## Guides

[Algebraic numbers and root objects](guide-algebraic-numbers.md)
