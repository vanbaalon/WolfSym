# trig.exact_values

> `trig.exact_values(expr)`  
> expr with the exact values of trigonometric functions at rational multiples of π with denominators 5, 8, 10, 12, of their inverses, and of polygamma(1, 1/4), polygamma(1, 3/4).

*Module:* `wolfsymb.trig`

## Details

- Denominators 1, 2, 3, 4, 6 fold at construction (L0: sin(π/6) = 1/2, sec(π/3) = 2, asin(√2/2) = π/4, atan(√3) = π/3). exact_values adds the nested radicals at 5, 8, 10, 12 (sin(π/5) = √(10 − 2√5)/4, cos(π/12) = (√6 + √2)/4), the inverse functions at those values (atan(2 − √3) = π/12, asin((√5 − 1)/4) = π/10), and polygamma(1, 1/4) = π² + 8 Catalan, polygamma(1, 3/4) = π² − 8 Catalan.
- `simplify` applies it; it is not an L0 rule because nested radicals would make construction expensive (see docs_external/semantics.md §4). Other denominators (π/7) stay symbolic.

## Examples

### Basic examples

```python
exact_values(sin(pi/5))
```
```text
= sqrt(10 - 2 * sqrt(5)) / 4
```

```python
exact_values(cos(pi/12) + tan(pi/8))
```
```text
= sqrt(2) * sqrt(3) / 4 + 5 * sqrt(2) / 4 - 1
```

```python
exact_values(atan(2 - sqrt(3))), exact_values(asin((sqrt(5) - 1)/4))
```
```text
= (pi / 12, pi / 10)
```

### Scope

```python
exact_values(polygamma(1, Fraction(1, 4)))
```
```text
= pi^2 + 8 * Catalan
```

```python
exact_values(sec(pi/5)), exact_values(cot(pi/12))
```
```text
= (4 / (sqrt(5) + 1), sqrt(3) + 2)
```

### Properties and relations

```python
# denominators 1, 2, 3, 4, 6 fold when built
sin(pi/6), sec(pi/3), atan(sqrt(3))
```
```text
= (1/2, 2, pi / 3)
```

```python
simplify(sin(pi/12))
```
```text
= sqrt(2) * (sqrt(3) - 1) / 4
```

```python
sin(pi/7), exact_values(sin(pi/7))
```
```text
= (sin(pi / 7), sin(pi / 7))
```

## Related functions

[`simplify`](simplify.md) · [`sin`](sin.md) · [`sec`](sec.md) · [`asin`](asin.md) · [`atan`](atan.md) · [`Catalan`](Catalan.md) · [`polygamma`](polygamma.md)

## Guides

[Trigonometric identities](guide-trigonometry.md)
