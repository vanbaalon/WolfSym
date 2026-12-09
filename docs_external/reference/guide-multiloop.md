# Multiloop Feynman integrals

Tools for multiloop computations in quantum field theory: integration-by-parts reduction of Feynman integrals to
master integrals, Symanzik polynomials and scaleless sectors. Symbol calculus, intersection numbers of twisted
cohomology and canonical differential equations are being added.

## IBP reduction

- [`ibp.Family`](ibp.Family.md) — an integral family I(a) = ∫ Π d^d k / Π D_b^(a_b): loop momenta, independent external momenta, the N = L(L+1)/2 + L E propagators (irreducible numerators included) and the values {(p_i, p_j): number} of all external scalar products.
- [`ibp.Family.reduce`](ibp.Family.reduce.md) — the reduction of each target index tuple to master integrals, exact in d.
- [`ibp.Family.sector_is_zero`](ibp.Family.sector_is_zero.md) — whether a sector (an index tuple, or a bit mask with bit b set when a_b > 0) is scaleless.
- [`ibp.Family.symanzik`](ibp.Family.symanzik.md) — (U, F), the Symanzik polynomials in the Feynman parameters x1, …, xN.

## Tutorial

```python
from wolfsymb import symbols
from wolfsymb.ibp import Family
k, p1, p2 = symbols("k p1 p2")
tri = Family([k], [p1, p2], [k**2, (k + p1)**2, (k + p1 + p2)**2],
             {(p1, p1): 0, (p2, p2): 0, (p1, p2): 5/2})     # s = (p1 + p2)^2 = 5
r = tri.reduce([(1, 1, 1)])
r.masters                                    # [(1, 0, 1)]: the bubble in s
r.rule((1, 1, 1))                            # {(1, 0, 1): -2 (d - 3)/(5 (d - 4))}
```
