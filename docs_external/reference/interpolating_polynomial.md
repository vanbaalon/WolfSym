# interpolating_polynomial

> `interpolating_polynomial(values, x)`  
> the polynomial of degree below n through the values at x = 1, ..., n.
>
> `interpolating_polynomial([(x1, y1), ...], x)`  
> the polynomial through the given points.

*Module:* `wolfsymb`

## Details

- Mathematica: `InterpolatingPolynomial[data, x]` (which returns the Newton form; WolfSymb returns the expanded polynomial).
- The abscissae must be distinct rational numbers; the values may be symbolic (rational functions of other symbols).

## Examples

### Basic examples

```python
interpolating_polynomial([1, 4, 9, 16], x)
```
```text
= x^2
```

```python
interpolating_polynomial([(0, 1), (1, 3), (3, 2)], x)
```
```text
= 17 * x / 6 - 5 * x^2 / 6 + 1
```

### Scope

```python
interpolating_polynomial([(0, a), (1, b)], x)
```
```text
= x * (b - a) + a
```

### Properties and relations

```python
p = interpolating_polynomial([(-1, 4), (0, 1), (2, 7)], x)
[substitute(p, {x: v}) for v in (-1, 0, 2)]
```
```text
= [4, 1, 7]
```

### Possible issues

```python
# raises: the abscissae must be distinct
interpolating_polynomial([(1, 2), (1, 3)], x)
```
```text
! ValueError: interpolating_polynomial: the abscissae must be distinct
```

### Scripts

```ws
interpolatingPolynomial({{0, 1}, {1, 3}, {3, 2}}, x)
```
```text
17 * x / 6 - 5 * x^2 / 6 + 1
```

## Errors

- `E_USAGE`: repeated abscissae or no data

## Algorithms and credits

- Newton's divided differences, then conversion to the monomial basis; coefficient arithmetic in Q or in canonical rational functions. K. O. Geddes, S. R. Czapor, G. Labahn, *Algorithms for Computer Algebra*, Kluwer (1992); J. von zur Gathen, J. Gerhard, *Modern Computer Algebra*, 3rd ed., Cambridge University Press (2013).

## Related functions

[`polynomial_remainder`](polynomial_remainder.md) · [`solve_linear`](solve_linear.md)

## Guides

[Polynomial toolkit: division, gcd, subresultants, square-free parts, decomposition, root isolation](guide-polytools.md)
