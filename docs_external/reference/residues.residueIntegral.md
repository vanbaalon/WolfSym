# residues.residueIntegral

> `residues.residueIntegral(f, x, a, b, assume=None)`  
> the value of ∫_a^b f dx by contour integration, or None when the method does not apply.

*Module:* `wolfsymb.residues`

## Details

- Rational R(x) over (−∞, ∞): residues in the upper half plane. R(x) cos(kx), R(x) sin(kx), R(x) e^{ikx}: Jordan's lemma, each exponential closed in its own half plane (`residues.fourierParts` splits f). Even integrands over (0, ∞): half of the real line (∫₀^∞ sin x/x = π/2).
- Poles on the real axis: the average of the contours just above and just below the axis; simple poles give the Cauchy principal value (integrate adds the message W_PRINCIPAL), a pole of order ≥ 2 is refused (the integral diverges and has no principal value).
- Keyhole contour on (0, ∞): x^(a−1) R(x) for non-integer a (π/sin(πa) Σ Res (−z)^(a−1) R) and R(x) logⁿx (residues of R(z) log(−z)ⁿ⁺¹); c x^p/(xⁿ + b) directly (G&R 3.241.2). Rational functions of sin t, cos t over a period: z = e^{it}, residues inside the unit circle.
- Roots must be expressible in radicals (factors over Q(i) of degree ≤ 2, binomials, biquadratics). A root that depends on parameters is placed in its half plane at the sample point from `assume`.
- Finite intervals: rational × cos/sin/exp(ikx) is split into partial fractions; each pole gives Ei(ik(x − c)) or −E₁(−ik(x − c)) of complex arguments, the branch chosen by the half plane of the pole so that the antiderivative is continuous on [a, b] (a pole inside is refused).
- Usually called through `integrate(f, x, a, b)`; the value returned here is not yet verified.

## Examples

### Basic examples

```python
residueIntegral(1/(x**4 + 1), x, -oo, oo)
```
```text
= sqrt(2) * pi / 2
```

```python
residueIntegral(x**Fraction(-1, 2)/(1 + x), x, 0, oo)
```
```text
= pi
```

```python
residueIntegral(1/(2 + cos(t)), t, 0, 2*pi)
```
```text
= 2 * sqrt(3) * pi / 3
```

### Scope

```python
residueIntegral(cos(x)/(1 + x**2), x, 0, 1)  # finite interval: Ei of complex arguments
```
```text
= 1/4 * I * exp(-1) * expIntegralEi(1 - I) - 1/4 * I * exp(-1) * expIntegralEi(1 + I) - 1/4 * I * exp(1) * expIntegralE(1, 1 - I) + 1/4 * I * exp(1) * expIntegralE(1, 1 + I)
```

```python
residueIntegral(x*sin(x)/(x**2 + x + 1), x, -1, 2)
```
```text
= exp(-I * (-1/2 * I * sqrt(3) - 1/2)) * expIntegralEi(-I * (1/2 * I * sqrt(3) + 5/2)) * (sqrt(3) + 3 * I) / 12 - exp(-I * (-1/2 * I * sqrt(3) - 1/2)) * expIntegralEi(-I * (1/2 * I * sqrt(3) - 1/2)) * (sqrt(3) + 3 * I) / 12 - exp(I * (-1/2 * I * sqrt(3) - 1/2)) * expIntegralE(1, -I * (1/2 * I * sqrt(3) - 1/2)) * (sqrt(3) + 3 * I) / 12 + exp(I * (-1/2 * I * sqrt(3) - 1/2)) * expIntegralE(1, -I * (1/2 * I * sqrt(3) + 5/2)) * (sqrt(3) + 3 * I) / 12 - exp(-I * (1/2 * I * sqrt(3) - 1/2)) * expIntegralE(1, I * (-1/2 * I * sqrt(3) - 1/2)) * (sqrt(3) - 3 * I) / 12 + exp(-I * (1/2 * I * sqrt(3) - 1/2)) * expIntegralE(1, I * (5/2 - 1/2 * I * sqrt(3))) * (sqrt(3) - 3 * I) / 12 - exp(I * (1/2 * I * sqrt(3) - 1/2)) * expIntegralEi(I * (-1/2 * I * sqrt(3) - 1/2)) * (sqrt(3) - 3 * I) / 12 + exp(I * (1/2 * I * sqrt(3) - 1/2)) * expIntegralEi(I * (5/2 - 1/2 * I * sqrt(3))) * (sqrt(3) - 3 * I) / 12
```

### Options

```python
residueIntegral(cos(a*x)/(1 + x**2), x, -oo, oo, assume='a > 0')
```
```text
= pi * exp(-a)
```

### Properties and relations

```python
# integrate uses it and verifies the value; lastMethod names the route
from wolfsymb.definite import lastMethod
integrate(cos(x)/(1 + x**2), x, -oo, oo), lastMethod()['method']
```
```text
= (pi * exp(-1), 'residues')
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `assume` |  | `None` | region of the parameters (as for `integrate`): its sample point decides on which side of the contour a parameter-dependent pole lies |

## Related functions

[`integrate`](integrate.md) · [`residues.fourierParts`](residues.fourierParts.md) · [`residue`](residue.md) · [`definite.lastMethod`](definite.lastMethod.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)
