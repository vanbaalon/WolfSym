# galois_group

> `galois_group(poly, x=None)`  
> the Galois group of an irreducible polynomial over Q of degree 2 to 11, as `TransitiveGroup(n, k)`.

*Module:* `wolfsymb.galois`

## Details

- Mathematica 15 has the symbol `GaloisGroup` without an implementation for polynomials, so the results are checked against the discriminant, the Frobenius cycle types, classical examples and the LMFDB.
- Degree 8 to 11 descends from S_n or A_n through the maximal transitive subgroups (tables built by tools/make_transitive_groups.py) with relative resolvents; `generators()` then act on the roots in Root order (Gal = p T(n, k) p^-1, p from `root_permutation()`).
- `to_radicals` uses it to skip the cyclotomic search for non-abelian fields (Kronecker–Weber), and `is_solvable_quintic` when Dummit's resolvent has a repeated root.

## Examples

### Basic examples

```python
galois_group(x**5 - 5*x + 12)
```
```text
= TransitiveGroup(5, 2)
```

```python
g = galois_group(x**7 - 7*x + 3)
g.name, g.order, g.solvable
```
```text
= ('PSL(3,2)', 168, False)
```

```ws
galoisGroup(x^5 - 2)
```
```text
TransitiveGroup(5, 3)
```

### Scope

```python
galois_group(x**3 - 3*x + 1, x=x).order
```
```text
= 3
```

```python
[galois_group(p).name for p in [x**3 - 2, x**4 + 1, x**4 - 2, x**6 + x**5 + x**4 + x**3 + x**2 + x + 1]]
```
```text
= ['S3', 'V4', 'D4', 'C6']
```

```python
galois_group(x**3 - 3*x + 1).is_abelian(), galois_group(x**3 - 2).is_abelian()
```
```text
= (True, False)
```

```python
galois_group(x**5 - 2).generators()
```
```text
= [(2, 5, 1, 3, 4), (1, 5, 4, 2, 3)]
```

```python
g = galois_group(x**8 - 2)
g, g.name, g.order
```
```text
= (TransitiveGroup(8, 8), '2D_8(8)=[D(4)]2', 16)
```

```python
galois_group(x**9 - 3*x**7 - x**6 + 3*x**5 + 2*x**4 + 4*x**3 - x**2 - 5*x + 1).name
```
```text
= S(3)[x]3
```

```python
[galois_group(p).name for p in [x**11 - 2, x**11 - x - 1]]
```
```text
= ['F_110(11)=11:10', 'S11']
```

```python
g = galois_group(x**8 - 2)
g.root_permutation(), g.generators()[0]
```
```text
= ((1, 5, 4, 0, 2, 3, 7, 6), (4, 7, 2, 5, 3, 8, 6, 1))
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `x` |  | `None` |  |

## Returns

GaloisGroup: degree, index, order, name, solvable, is_abelian(), generators() (permutations of the roots in Mathematica's Root order), root_permutation(), observed_cycle_types

## Errors

- `E_UNSUPPORTED_DOMAIN`: reducible polynomial, or degree above 11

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

[`transitive_group`](transitive_group.md) · [`to_radicals`](to_radicals.md) · [`splitting_field`](splitting_field.md)

## Guides

[Algebraic numbers and root objects](guide-algebraic-numbers.md)
