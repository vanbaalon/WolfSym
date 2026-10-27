# summation.closed_product

> `summation.closed_product(f, k, a, b)`  
> Π_{k=a}^{b} f with a symbolic upper bound, as factorials and Pochhammer symbols.

*Module:* `wolfsymb.summation`

## Details

- f = lc Π (k + rᵢ)^(eᵢ) over Q gives lc^(b − a + 1) Π Γ(b + rᵢ + 1)^(eᵢ)/Γ(a + rᵢ)^(eᵢ), written with factorial and pochhammer; a zero factor in the range is detected. An infinite product (b = oo, integer a) converges when the degrees agree, the leading coefficient is 1 and the shifts rᵢ balance, and equals Π Γ(a + rᵢ)^(−eᵢ) (Gauss), with Gaussian-rational shifts folded into sinh: Π(1 + 1/k²) = sinh(π)/π. Factors that do not split over Q(i) (k² + 2) and divergent products raise UnsupportedDomainError.

## Examples

### Basic examples

```python
closed_product(k + Fraction(1, 2), k, 1, n)
```
```text
= pochhammer(3/2, n)
```

```python
closed_product((k + 1)/k, k, 1, n)
```
```text
= n + 1
```

```python
closed_product(2*k, k, 1, n)
```
```text
= 2^n * factorial(n)
```

### Scope

```python
closed_product(1 - 1/k**2, k, 2, oo)
```
```text
= 1/2
```

```python
closed_product(1 + 1/k**2, k, 1, oo)
```
```text
= sinh(pi) / pi
```

```python
closed_product(k**2/(k**2 - Fraction(1, 4)), k, 1, oo)
```
```text
= pi / 2
```

### Possible issues

```python
try:
    closed_product(k**2 + 2, k, 1, n)
except Exception as err:
    print(err)
```
```text
no closed form for this product: the factor k^2 + 2 is not linear in k over Q
```

### Scripts

```ws
product[k : 1 .. n](k)
product[k : 1 .. n](k + 1/2)
```
```text
factorial(n)
pochhammer(3/2, n)
```

## Errors

- `E_UNSUPPORTED_DOMAIN`: a divergent infinite product, or a factor that is not linear over Q(i)

## Related functions

[`product`](product.md) · [`summation.closed_sum`](summation.closed_sum.md) · [`pochhammer`](pochhammer.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)
