# zeta_basis

> `zeta_basis(w)`  
> the irreducible MZVs of weight ≤ w used by zeta_reduce, as index tuples.
>
> `zeta_basis(w, alternating=True)`  
> the generators of the Euler sums of weight ≤ w.

*Module:* `wolfsymb`

## Details

- The basis is the one zeta_reduce reduces to (the Data Mine basis, weights up to 18 for MZVs); an index tuple (s1, …, sk) stands for ζ(s1, …, sk), a negative index for an alternating slot.
- Of the single zeta values only ζ(2) appears: ζ(2k) is a rational multiple of ζ(2)^k.

## Examples

### Basic examples

```python
zeta_basis(13)
```
```text
= [(2,), (3,), (5,), (7,), (5, 3), (9,), (7, 3), (11,), (5, 3, 3), (9, 3), (6, 4, 1, 1), (13,), (7, 3, 3), (5, 5, 3)]
```

```python
zeta_basis(6, alternating=True)
```
```text
= [(-1,), (2,), (3,), (2, -2), (3, 1, -1), (5,), (3, 1, 1, -1), (3, -3)]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `alternating` | bool | `False` | The irreducible MZVs (as index tuples) of weight <= `weight` used by zeta_reduce; alternating=True gives the basis of Euler sums (negative index = alternating slot). |

## Algorithms and credits

- Relations: K. Ihara, M. Kaneko, D. Zagier, *Derivation and double shuffle relations for multiple
  zeta values*, Compositio Math. 142 (2006), [doi:10.1112/S0010437X0500182X](https://doi.org/10.1112/S0010437X0500182X);
  M. E. Hoffman, *Quasi-shuffle products* (2000).
- Basis, doubling and generalised doubling relations for Euler sums, and the reference tables
  (used as a golden test through weight 13): J. Blümlein, D. J. Broadhurst, J. A. M. Vermaseren,
  *The Multiple Zeta Value Data Mine*, Comput. Phys. Commun. 181 (2010), [arXiv:0907.2557](https://arxiv.org/abs/0907.2557).
- Dimensions: D. Zagier (conjecture), F. Brown, *Mixed Tate motives over Z*, Ann. Math. 175 (2012)
  (upper bound), [arXiv:1102.1312](https://arxiv.org/abs/1102.1312); Euler sums: D. J. Broadhurst,
  P. Deligne (Fibonacci dimensions).
- Linear algebra: online sparse echelon form modulo 62-bit primes (FLINT), CRT and rational
  reconstruction, exact verification over Q.

## Related functions

[`zeta_reduce`](zeta_reduce.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
