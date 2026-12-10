# hermiteDecomposition

> `hermiteDecomposition(m)`  
> {U, H}: the Hermite normal form H of the integer matrix m and a unimodular U with U.m == H.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `HermiteDecomposition[m]`. H is unique (nonzero rows first, positive pivots, entries above a pivot in [0, pivot)) and agreed with Mathematica 15 on all 53 test matrices. U is not unique: it satisfied U.m == H with det U = +-1 everywhere and equalled Mathematica's U in 23 of 53 cases.
- C++ on FLINT: H by Pernet-Stein; U from the transform of m restricted to H's pivot columns, so rank-deficient matrices stay fast. A 390 x 80 matrix takes 0.2 s (Mathematica 15: 1.1-1.3 s); its U entries can be about twice as long as Mathematica's.
- Python: `hermite_decomposition(m)` and `hermite_normal_form(m)` (H only, about twice as fast).

## Examples

### Basic examples

```ws
hermiteDecomposition({{2, 4, 4}, {-6, 6, 12}, {10, -4, -16}})
```
```text
{{{1, 0, 0}, {-1, 3, 2}, {3, -4, -3}}, {{2, 4, 4}, {0, 6, 0}, {0, 0, 12}}}
```

```ws
m := {{1, 2}, {3, 4}, {5, 6}}
r := hermiteDecomposition(m)
dot(first(r), m)
last(r)
```
```text
{{1, 0}, {0, 2}, {0, 0}}
{{1, 0}, {0, 2}, {0, 0}}
```

## Related functions

[`lattice_reduce`](lattice_reduce.md) · [`hermite_decomposition`](hermite_decomposition.md) · [`findIntegerNullVector`](findIntegerNullVector.md)

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)
