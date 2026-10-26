# hypergeom.hyper_unit_argument

> `hypergeom.hyper_unit_argument((a_list, b_list))`  
> the behaviour of q+1Fq at z = 1: s, the case (generic / zero-balanced / integer-balanced), the exact leading term, F(1) and the certified connection constants with closed forms.

*Module:* `wolfsymb.hypergeom`

## Details

- Closed forms: Γ(−s) ∏Γ(b)/∏Γ(a) for the element (1 − z)^s; −∏Γ(b)/∏Γ(a) for log(1 − z) when s = 0; (−1)^(m+1)/m! ∏Γ(b)/∏Γ(a) for (1 − z)^m log(1 − z) when s = m; for 3F2 the analytic constants through a 3F2 at unit argument and the zero-balanced constant through a 4F3 at unit argument.
- `buhring_coefficients` gives g_n(0), g_n(s) of the continuation formula (mpmath).

## Examples

### Basic examples

```python
U = hyper_unit_argument(([r(1, 3), r(1, 2), r(2, 3)], [1, r(1, 2)]))
U.case, U.leading
```
```text
= ('zero_balanced', L - log(1 - z) / (Gamma(1/3) * Gamma(2/3)))
```

```python
U.constants['C2']['exact']
```
```text
= -1 / (Gamma(1/3) * Gamma(2/3))
```

### Scope

```python
hyper_unit_argument(([r(1, 3), r(1, 2), r(2, 3)], [r(3, 2), 1])).leading
```
```text
= F1 + Gamma(3/2) * log(1 - z) * (1 - z) / (Gamma(1/3) * Gamma(1/2) * Gamma(2/3))
```

### Options

```python
x = symbol('x')
hyper_unit_argument([r(1, 3), r(1, 2), r(2, 3)], b=[r(3, 2), 1], variable=x, digits=15).leading
```
```text
= F1 + Gamma(3/2) * log(1 - x) * (1 - x) / (Gamma(1/3) * Gamma(1/2) * Gamma(2/3))
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `b` |  | `None` | the lower parameters when F is given as the list of upper parameters |
| `variable` |  | `None` | the variable of the leading term (default: the head's symbolic argument, else z) |
| `digits` | int | `30` | correct significant digits of numerical results |

## Algorithms and credits

- W. Bühring, "The behavior at unit argument of the hypergeometric function 3F2", SIAM J. Math. Anal. 18 (1987)
  1227-1234; "Generalized hypergeometric functions at unit argument", Proc. AMS 114 (1992) 145-153; W. Bühring
  and H. M. Srivastava, arXiv:math/0102032 (eqs. 2.9-2.16: Nørlund's coefficients and the continuation formula,
  3.1: g_0(s) = Γ(−s), 3.15: 3F2 constants through a 3F2 at unit argument, 4.1-4.5: the zero-balanced case).
- N. E. Nørlund, "Hypergeometric functions", Acta Math. 94 (1955) 289-349; DLMF 16.4, 16.11.
- Certified values: the HG3 path transport (canonical Frobenius basis at z = 1, Mezzarobba's design); the closed
  forms are checked against those balls; Bühring's series (Levin's u-transform) and mpmath are independent
  cross-checks.

## Related functions

[`hypergeom.pfq_near_one`](hypergeom.pfq_near_one.md)

## Guides

[Hypergeometric shifts, poles and limits](guide-hypergeometric-symbolic.md)
