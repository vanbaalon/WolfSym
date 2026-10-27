# legendreP

> `legendreP(n, x)`  
> the Legendre function of the first kind P_n(x).
>
> `legendreP(n, m, x)`  
> the associated Legendre function P_n^m(x) (Ferrers form).
>
> `legendreP(n, m, type, x)`  
> P_n^m(x) of type 1, 2 or 3.

*Module:* `wolfsymb`

## Details

- Integer degree n (or n < 0, P_(−n−1) = P_n) expands at construction: legendreP(3, x) is the polynomial; for integer order |m| ≤ n the associated function is (−1)^m (1 − x²)^(m/2) dᵐP_n/dxᵐ (types 1, 2) or (x² − 1)^(m/2) dᵐP_n/dxᵐ (type 3); P_n^m = 0 for |m| > n; P_n^(−m) = (−1)^m (n − m)!/(n + m)! P_n^m. legendreP(n, 1) = 1 for every n; legendreP(n, 0, x) is legendreP(n, x), type 1 is the 3-argument form.
- Derivative in x by the recurrence (x² − 1) dP_n^m/dx = n x P_n^m − (n + m) P_(n−1)^m, for every type; d/dn and d/dm are derivative heads. Values certified by Arb for complex n, m, x.
- Holonomic: legendreP is a kernel of `telescoping.holonomicTelescoping` and of `integrate` (G&R 7.141.5: ∫₁^∞ e^(−px) P_ν(x) dx = √(2/(πp)) K_(ν+½)(p)). `hyper_simplify` writes 2F1(a, 1 − a; 1; z) as legendreP(−a, 1 − 2z); `hypergeom.legendre_to_hyper` goes the other way.
- Closed sums give Legendre functions: Σ_k C(n, k) C(n + k, k) xᵏ = P_n(1 + 2x).

## Definition

Conventions (Mathematica's `LegendreP[n, m, type, z]`, `LegendreQ[n, m, type, z]`; the type is 1, 2 or 3):

| type | P_n^m(z) | Q_n^m(z) |
|---|---|---|
| 1 (default) | Ferrers form (1 + z)^(m/2) (1 − z)^(−m/2) 2F1~(−n, n + 1; 1 − m; (1 − z)/2); cuts (−∞, −1) and (1, ∞) | Ferrers on −1 < z < 1, Hobson form elsewhere (cut (−∞, 1)) |
| 2 | the same Ferrers form on the whole plane | Ferrers form (cuts (−∞, −1), (1, ∞)) |
| 3 | Hobson form (z + 1)^(m/2) (z − 1)^(−m/2) 2F1~(−n, n + 1; 1 − m; (1 − z)/2); cut (−∞, 1) | Hobson form, real for z > 1 |

The two powers are taken separately (principal branches), as in Arb and mpmath (`legenp(n, m, z, type=2 or 3)`).
Real values on (−1, 1) are those of the Ferrers functions: P_1^1(x) = −√(1 − x²). The conventions of the type
argument were fixed from the definitions above, not by comparison with a Mathematica kernel.

## Examples

### Basic examples

```python
legendreP(3, x)
```
```text
= 5 * x^3 / 2 - 3 * x / 2
```

```python
legendreP(2, 1, x)
```
```text
= -3 * x * sqrt(1 - x^2)
```

```python
legendreP(1, 1, 3, x)
```
```text
= sqrt(x^2 - 1)
```

```python
evaluate(legendreP(Fraction(1, 2), Fraction(3, 10)), backend='arb', digits=20)
```
```text
= 0.70093853096965508868
```

### Scope

```python
evaluate(legendreP(Fraction(3, 2), Fraction(1, 3), 3, Fraction(5, 2)), backend='arb', digits=20)
```
```text
= 5.6370646826840500041
```

```python
diff(legendreP(n, x), x)
```
```text
= (n * x * legendreP(n, x) - n * legendreP(n - 1, x)) / (x^2 - 1)
```

```python
legendreP(n, 1), legendreP(4, -1)
```
```text
= (1, 1)
```

### Options

```python
legendreP(n, m, x, type=3)  # the keyword form of legendreP(n, m, 3, x)
```
```text
= legendreP(n, m, 3, x)
```

```python
legendreP(n, x, type=2)
```
```text
= legendreP(n, x)
```

### Applications

```python
integrate(exp(-p*x)*legendreP(nu, x), x, 1, oo, assume='p > 0')
```
```text
= sqrt(2) * besselK(nu + 1/2, p) / (sqrt(pi) * sqrt(p))
```

### Properties and relations

```python
from wolfsymb.hypergeom import legendre_to_hyper, hyper_simplify
hyper_simplify(hypergeometricPFQ([-nu, nu + 1], [1], (1 - x)/2))
```
```text
= legendreP(nu, x)
```

```python
legendre_to_hyper(legendreP(n, m, x))
```
```text
= hypergeometric2F1Regularized(-n, n + 1, 1 - m, (1 - x) / 2) * (1 - x)^(-m / 2) * (x + 1)^(m / 2)
```

```python
from wolfsymb.summation import closed_sum
k = symbol('k')
binomial = function('binomial', 2)
closed_sum(binomial(n, k)*binomial(n + k, k)*3**k, k, 0, n)
```
```text
= legendreP(n, 7)
```

```python
integrate(legendreP(nu, x), x)
```
```text
= (x * legendreP(nu, x) - legendreP(nu - 1, x)) / (nu + 1)
```

### Possible issues

```python
# Arb has no enclosure for the Ferrers Q of non-integer order outside (-1, 1)
evaluate(legendreP(Fraction(1, 2), 2), backend='arb', digits=15)
```
```text
= 1.32913816218536
```

### Scripts

```ws
legendreP(3, 1/2)
legendreP(2, 1, 3, 2)
N(legendreP(1/2, 3/10), 12)
```
```text
-7/16
6 * sqrt(3)
0.700938530970
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `type` |  | `None` |  |

## Conventions

- Mathematica's argument order (degree, order, type, argument)
- type 1 default; see the table below

## Algorithms and credits

- Values: Arb (F. Johansson), `acb_hypgeom_legendre_p`, `acb_hypgeom_legendre_q`; types 1 and 2 use Arb's type 0
  (Ferrers form), type 3 its type 1 (Hobson form). Known limitation: Arb gives no enclosure for the Ferrers Q of
  non-integer order outside (−1, 1) (a NumericalPrecisionError is raised there).
- NIST DLMF §14.3 (definitions), §14.10 (recurrences), §14.5(iii) (special values).

## Related functions

[`legendreQ`](legendreQ.md) · [`hypergeom.legendre_to_hyper`](hypergeom.legendre_to_hyper.md) · [`hyper_simplify`](hyper_simplify.md) · [`besselJ`](besselJ.md) · [`ellipticK`](ellipticK.md) · [`telescoping.holonomicTelescoping`](telescoping.holonomicTelescoping.md)

## Guides

[Legendre functions](guide-legendre.md)
