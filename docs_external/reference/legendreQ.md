# legendreQ

> `legendreQ(n, x)`  
> the Legendre function of the second kind Q_n(x).
>
> `legendreQ(n, m, x)`  
> the associated function Q_n^m(x).
>
> `legendreQ(n, m, type, x)`  
> Q_n^m(x) of type 1, 2 or 3.

*Module:* `wolfsymb`

## Details

- Not expanded for integer degree (the logarithmic form depends on the type); values certified by Arb. Default (type 1): the Ferrers function on −1 < x < 1, the Hobson function (real for x > 1, cut (−∞, 1)) elsewhere. Derivative in x by the same recurrence as `legendreP`.
- `hypergeom.legendre_to_hyper` writes the Hobson form (type 3, |x| > 1) with a 2F1 in 1/x².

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
evaluate(legendreQ(1, Fraction(1, 2)), backend='arb', digits=20)  # -0.7253
```
```text
= -0.72534692783297257715
```

```python
evaluate(legendreQ(1, 2), backend='arb', digits=20)
```
```text
= 0.098612288668109691395
```

```python
diff(legendreQ(n, x), x)
```
```text
= (n * x * legendreQ(n, x) - n * legendreQ(n - 1, x)) / (x^2 - 1)
```

### Scope

```python
evaluate(legendreQ(Fraction(3, 2), Fraction(1, 3), 3, Fraction(5, 2)), backend='arb', digits=20)
```
```text
= 0.015517511152218111571 + 0.026877117722658439733*I
```

```python
legendreQ(n, m, 1, x)
```
```text
= legendreQ(n, m, x)
```

### Options

```python
legendreQ(n, x, type=3)  # legendreQ(n, 0, 3, x)
```
```text
= legendreQ(n, 0, 3, x)
```

### Properties and relations

```python
from wolfsymb.hypergeom import legendre_to_hyper
evaluate(legendre_to_hyper(legendreQ(Fraction(3, 2), Fraction(1, 3), 3, Fraction(5, 2))), backend='arb', digits=20)
```
```text
= 0.015517511152218111571 + 0.026877117722658439733*I
```

### Scripts

```ws
N(legendreQ(1, 1/2), 12)
N(legendreQ(1, 2), 12)
```
```text
-0.725346927833
0.0986122886681
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `type` |  | `None` |  |

## Conventions

- see `legendreP` for the types

## Algorithms and credits

- Values: Arb (F. Johansson), `acb_hypgeom_legendre_p`, `acb_hypgeom_legendre_q`; types 1 and 2 use Arb's type 0
  (Ferrers form), type 3 its type 1 (Hobson form). Known limitation: Arb gives no enclosure for the Ferrers Q of
  non-integer order outside (−1, 1) (a NumericalPrecisionError is raised there).
- NIST DLMF §14.3 (definitions), §14.10 (recurrences), §14.5(iii) (special values).

## Related functions

[`legendreP`](legendreP.md) · [`hypergeom.legendre_to_hyper`](hypergeom.legendre_to_hyper.md)

## Guides

[Legendre functions](guide-legendre.md)
