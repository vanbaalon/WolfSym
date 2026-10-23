# mzv

> `mzv(s1, ..., sk)`  
> the multiple zeta value or Euler sum with indices s (negative = alternating slot); depth 1 keeps the alternating meaning.

*Module:* `wolfsymb`

## Details

- `mzv(-1)` is the alternating sum Σ (−1)ⁿ/n = −log 2, unlike `zeta(-1)` (the Riemann value −1/12).
- `mzv(s)` with a single positive index is `zeta(s)`.

## Definition

$$\zeta(s_1,\ldots,s_k) = \sum_{n_1 > \cdots > n_k \ge 1} \prod_{j=1}^{k} \frac{\sigma_j^{\,n_j}}{n_j^{|s_j|}},\qquad \sigma_j = \operatorname{sign}(s_j),$$

with weight $|s_1| + \cdots + |s_k|$ and depth $k$; negative indices give alternating (Euler)
sums. The sum converges unless $s_1 = 1$.

## Examples

### Basic examples

```python
mzv(-1)
```
```text
= mzv(-1)
```

```python
mzv(3, 2)
```
```text
= zeta(3, 2)
```

```python
evaluate(mzv(-1), backend='arb', digits=20)
```
```text
= -0.69314718055994530942
```

### Properties and relations

```python
zeta_reduce(mzv(-1))
```
```text
= -log(2)
```

```python
zeta_reduce(mzv(-2, 1))
```
```text
= zeta(3) / 8
```

```python
zeta(-1) == mzv(-1)
```
```text
= False
```

## Related functions

[`zeta`](zeta.md) · [`zeta_reduce`](zeta_reduce.md) · [`polylog.euler_sum`](polylog.euler_sum.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
