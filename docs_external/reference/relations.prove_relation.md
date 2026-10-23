# relations.prove_relation

> `prove_relation(values, coefficients)`  
> tries to prove Σ aᵢxᵢ = 0 exactly (zeta_reduce, then exact expansion): "proved" or "unproved".

*Module:* `wolfsymb.relations`

## Details

- "unproved" is not a disproof; the exact remainder is returned in `.residual`.

## Examples

### Basic examples

```python
prove_relation([zeta(2, 1), zeta(3)], [1, -1])
```
```text
= Proof(status='proved', method='zeta_reduce', residual=None)
```

```python
prove_relation([pi, E], [1, -1]).status
```
```text
= unproved
```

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

[`zeta_reduce`](zeta_reduce.md) · [`relations.find_integer_relation`](relations.find_integer_relation.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
