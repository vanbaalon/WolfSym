# Series.diff

> `s.diff()`  
> the derivative d/dx of the series, term by term (the remainder order drops by one).

*Module:* `wolfsymb`

## Details

- Laurent and Puiseux exponents are lowered by one (1/x → −1/x²); the series stays lazy, so further terms are computed on demand.

## Examples

### Basic examples

```python
series(exp(x), x, 0, 5).diff()
```
```text
= 1 + x + x^2 / 2 + x^3 / 6 + x^4 / 24 + O(x^5)
```

```python
series(atan(x), x, 0, 7).diff()
```
```text
= 1 - x^2 + x^4 - x^6 + O(x^7)
```

### Properties and relations

```python
series(log(1 + x), x, 0, 5).diff() - series(1/(1 + x), x, 0, 4)
```
```text
= O(x^5)
```

## Related functions

[`Series`](Series-class.md) · [`diff`](diff.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
