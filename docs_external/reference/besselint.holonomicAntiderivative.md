# besselint.holonomicAntiderivative

> `besselint.holonomicAntiderivative(f, x, maxdegree=8)`  
> an antiderivative of P(x) g(x) in the module of the special factor g and its derivative, or None.

*Module:* `wolfsymb.besselint`

## Details

- For f = Σ P(x) g(x) (g a product of hyperexponential and second-order special factors, the Pfaffian system of `telescoping.holonomicSystem`) an ansatz q′ + q A = P e₀ with q rational (denominator from A, numerator degree increasing) is solved by exact linear algebra; the result is checked numerically against f at three points. ∫K(m) dm = 2(E(m) − (1 − m)K(m)), ∫x J₀(x) dx = x J₁(x), ∫x K₀(x) dx = −x K₁(x), ∫P_ν = (x P_ν − P_(ν−1))/(ν + 1); None when there is none (∫J₀, ∫K₀ need Struve functions).
- `integrate` uses it as the last antiderivative route; endpoint limits of K_n, Y_n at 0 use their Frobenius series (`besselint.bessel_limit`), never a Taylor expansion.

## Examples

### Basic examples

```python
holonomicAntiderivative(ellipticK(x), x)
```
```text
= -2 * (ellipticE(x) - ellipticK(x) * (1 - x)) * (x - 1) / (1 - x)
```

```python
holonomicAntiderivative(x*besselJ(0, x), x)
```
```text
= x * besselJ(1, x)
```

### Options

```python
holonomicAntiderivative(x**3*besselK(0, x), x, maxdegree=4)
```
```text
= -2 * x^2 * besselK(0, x) - besselK(1, x) * (x^3 + 4 * x)
```

### Properties and relations

```python
integrate(ellipticK(t*x), x, 0, 1, assume='0 < t < 1')
```
```text
= 2 * (ellipticK(t) * (t - 1) + ellipticE(t)) / t
```

```python
holonomicAntiderivative(besselJ(0, x), x)  # None: needs Struve
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `maxdegree` | int | `8` | largest degree of the numerator ansatz added to the degree of P (default 8) |

## Related functions

[`integrate`](integrate.md) · [`telescoping.holonomicSystem`](telescoping.holonomicSystem.md) · [`besselint.mellinIntegral`](besselint.mellinIntegral.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)
