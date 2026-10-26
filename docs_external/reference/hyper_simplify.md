# hyper_simplify

> `hyper_simplify(expr)`  
> expr with hypergeometric heads replaced by closed forms where a special case applies and its precondition is decided.
>
> `hyper_simplify(expr, explain=True)`  
> (expr, [(head, rules), ...]).

*Module:* `wolfsymb`

## Details

- Rules (wolfsymb.hypergeom.special.RULES): cancellation of equal upper and lower parameters (not for a non-positive integer pair); terminating series as polynomials (degree ≤ max_degree); 0F0 = exp, 1F0 = (1 − z)^(−a); 2F1(1, 1; 2; z) = −log(1 − z)/z; 2F1(1/2, 1; 3/2; z) (atan/atanh); 2F1(1/2, 1/2; 3/2; z) (asin/asinh); 1F1(1; 2; z); Bessel J, I, K forms of 0F1, 1F1(a; 2a; z), U(a, 2a, z); erf/erfi and the incomplete gamma function; 2F1 = 2K(m)/π and 2E(m)/π in the parameter m; U(a, a+1, z) = z^(−a); Gauss's sum at z = 1 (only when Re(c − a − b) > 0 is decided), Kummer's theorem at z = −1 (c = 1 + a − b), Gauss's second and Bailey's theorems at z = 1/2; the regularized function at a lower pole as the shifted series when that has a closed form.
- A rule never fires outside its precondition: an undecided sign, a lower pole of the ordinary function or a symbolic parameter where a number is needed leaves the head as it is. The closed forms agree with the heads on the principal branches, also on the cuts (each rule is checked numerically in tests/unit/test_hypergeom_special.py).

## Examples

### Basic examples

```python
hyper_simplify(hyper([-2, b], [c], x))
```
```text
= b * x^2 * (b + 1) / (c * (c + 1)) - 2 * b * x / c + 1
```

```python
hyper_simplify(hyper([Fraction(1, 2), Fraction(1, 2)], [2], 1))
```
```text
= 4 / pi
```

```python
hyper_simplify(hyper([Fraction(1, 2), Fraction(1, 2)], [1], Fraction(1, 3)))
```
```text
= 2 * ellipticK(1/3) / pi
```

### Scope

```python
hyper_simplify(hyper([1, 1], [2], x) + log(1 - x)/x)
```
```text
= 0
```

```python
hyper_simplify(hyper([Fraction(1, 2), 1], [Fraction(3, 2)], -x**2))
```
```text
= atan(x) / x
```

```python
hyper_simplify(hyper([a, b], [1 + a - b], -1))
```
```text
= Gamma(a / 2 + 1) * Gamma(a - b + 1) / (Gamma(a / 2 - b + 1) * Gamma(a + 1))
```

```python
hyper_simplify(hypergeometricU(Fraction(1, 2), Fraction(1, 2), x))
```
```text
= sqrt(pi) * erfc(sqrt(x)) * exp(x)
```

### Options

```python
hyper_simplify(hyper([-30, b], [c], x), max_degree=10)
```
```text
= hypergeometric2F1(-30, b, c, x)
```

```python
hyper_simplify(hyper([a, b], [b], x) + hyper([], [], x), explain=True)
```
```text
= (exp(x) + (1 - x)^(-a), [('hypergeometric2F1(a, b, b, x)', ['cancel', '1F0']), ('hypergeometricPFQ(0, 0, x)', ['0F0'])])
```

### Possible issues

```python
# Gauss's sum needs Re(c - a - b) > 0: here it is not decided, the head stays
hyper_simplify(hyper([a, b], [c], 1))
```
```text
= hypergeometric2F1(a, b, c, 1)
```

### Scripts

```ws
hyperSimplify(hyper({1, 1}, {2}, x))
hyperSimplify(hyper({-2, b}, {c}, x))
```
```text
-log(1 - x) / x
b * x^2 * (b + 1) / (c * (c + 1)) - 2 * b * x / c + 1
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `max_degree` | int | `200` | largest degree of a terminating series to expand |
| `explain` | bool | `False` | also return the rules applied per head |

## Returns

An expression (or a pair with explain=True).

## Algorithms and credits

- Values: F. Johansson, "Computing hypergeometric functions rigorously", ACM Trans. Math. Softw. 45 (2019),
  [arXiv:1606.06977](https://arxiv.org/abs/1606.06977); FLINT/Arb `acb_hypgeom_0f1`, `_1f1`, `_u`, `_2f1`
  (with the flags for exact integer parameter differences), `_pfq`.
- Conventions and identities: NIST DLMF chapters 13 (Kummer), 15 (Gauss), 16 (generalized), 10 (Bessel),
  [dlmf.nist.gov](https://dlmf.nist.gov); Mathematica's documentation of Hypergeometric2F1 etc.
- Oracle: Mathematica 15.0.1 (tests/fixtures/hypergeom/reference.json, 341 points, 50 digits).

## Related functions

[`hyper`](hyper.md) · [`hyper_eval`](hyper_eval.md) · [`simplify`](simplify.md)

## Guides

[Hypergeometric functions](guide-hypergeometric.md)
