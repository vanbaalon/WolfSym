# hypergeom.legendre_to_hyper

> `hypergeom.legendre_to_hyper(expr, regularized=True)`  
> every legendreP / legendreQ head of expr written with hypergeometric heads.

*Module:* `wolfsymb.hypergeom`

## Details

- P_n^m of types 1 and 2: (1 + x)^(m/2) (1 − x)^(−m/2) 2F1~(−n, n + 1; 1 − m; (1 − x)/2); type 3: (x + 1)^(m/2) (x − 1)^(−m/2) 2F1~(...). Q_n^m of type 3 (|x| > 1, Re x > 0): e^(iπm) √π Γ(n + m + 1) (x² − 1)^(m/2) / (2^(n+1) x^(n+m+1)) 2F1~((n + m + 2)/2, (n + m + 1)/2; n + 3/2; 1/x²). Q of types 1 and 2 are left unchanged.
- Checked against Arb's own Legendre values in the tests (all types, complex arguments).

## Examples

### Basic examples

```python
legendre_to_hyper(legendreP(n, x))
```
```text
= hypergeometric2F1(-n, n + 1, 1, (1 - x) / 2)
```

```python
legendre_to_hyper(legendreP(n, m, 3, x))
```
```text
= hypergeometric2F1Regularized(-n, n + 1, 1 - m, (1 - x) / 2) * (x - 1)^(-m / 2) * (x + 1)^(m / 2)
```

### Options

```python
legendre_to_hyper(legendreP(n, m, x), regularized=False)
```
```text
= hypergeometric2F1(-n, n + 1, 1 - m, (1 - x) / 2) * (1 - x)^(-m / 2) * (x + 1)^(m / 2) / Gamma(1 - m)
```

### Properties and relations

```python
from wolfsymb.hypergeom import hyper_simplify
hyper_simplify(legendre_to_hyper(legendreP(nu, x)))
```
```text
= legendreP(nu, x)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `regularized` | bool | `True` |  |

## Related functions

[`legendreP`](legendreP.md) · [`legendreQ`](legendreQ.md) · [`hyper_simplify`](hyper_simplify.md)

## Guides

[Legendre functions](guide-legendre.md)
