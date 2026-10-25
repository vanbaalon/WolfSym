# zeta_reduce

> `zeta_reduce(e)`  
> rewrites every multiple zeta value in e (expression or series) in the Data Mine basis.
>
> `zeta_reduce(e, even_basis="zeta")`  
> writes ζ(2) instead of π²/6.

*Module:* `wolfsymb`

## Details

- MZVs up to weight 18; Euler sums (alternating) up to weight 8. If an alternating sum occurs, every value in e uses the basis of Euler sums (which contains the MZV basis and log 2).
- Every relation used is a theorem, and each reduction is verified exactly over Q: the result is proved. Completeness (that the basis elements are independent) rests on the dimension conjecture; the basis size is checked against Zagier's (MZV) and Broadhurst–Deligne's (Euler sums) dimensions at each weight.
- Weights ≥ 10 are cached on disk (`~/.cache/wolfsymb`, or `$WOLFSYMB_CACHE_DIR`; `WOLFSYMB_NO_CACHE=1` disables).

## Examples

### Basic examples

```python
zeta_reduce(zeta(3, 1))
```
```text
= pi^4 / 360
```

```python
zeta_reduce(zeta(4, 2))
```
```text
= zeta(3)^2 - 4 * pi^6 / 2835
```

```python
zeta_reduce(zeta(3, 5))
```
```text
= zeta(3) * zeta(5) - pi^8 / 9450 - zeta(5, 3)
```

### Scope

```python
zeta_reduce(zeta(3)*zeta(5) - zeta(5, 3) - zeta(3, 5))
```
```text
= pi^8 / 9450
```

```python
zeta_reduce(zeta(-2, 1) + mzv(-1)**2)
```
```text
= log(2)^2 + zeta(3) / 8
```

```python
zeta_reduce(series(eta(symbol('u'), 3, 2), symbol('u'), 0, 1))
```
```text
= I * zeta(3) / u^2 - pi^4 / (30 * u) + (-1/2 * I * pi^2 * zeta(3) - 1/2 * I * zeta(5)) + u * (pi^6 / 189 + 4 * zeta(3)^2) + O(u^2)
```

### Options

```python
zeta_reduce(zeta(2, 2), even_basis='zeta')
```
```text
= 3 * zeta(2)^2 / 10
```

### Possible issues

```python
# raises: divergent words have no value
zeta_reduce(zeta(1, 2))
```
```text
! UnsupportedDomainError: zeta: the word must not start with the index 1
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `even_basis` | str | `'pi'` | Uses all double shuffle relations, Hoffman's relation and duality, weight by weight (up to weight 14); the result is a polynomial in pi^2 (or zeta(2) with even_basis="zeta") and the irreducibles zeta(3), zeta(5), zeta(5, 3), ... Alternating (Euler) sums such as mzv(-1) or zeta(-2, 1) are reduced up to weight 8 in a basis containing log(2); then every value in e uses that basis. |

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

[`zeta_basis`](zeta_basis.md) · [`zeta`](zeta.md) · [`mzv`](mzv.md) · [`relations.prove_relation`](relations.prove_relation.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
