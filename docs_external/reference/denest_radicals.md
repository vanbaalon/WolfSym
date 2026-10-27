# denest_radicals

> `denest_radicals(expr)`  
> replace nested square and cube roots of numeric algebraic numbers by denested forms.

*Module:* `wolfsymb.denest`

## Details

- `sqrt(a + b sqrt(c))` is denested when `a^2 - b^2 c` is a square in the base field, giving `sqrt((a+d)/2) +- sqrt((a-d)/2)`; the recursion over the multiquadratic field also finds `sqrt(2)+sqrt(3)+sqrt(5)` for `sqrt(10 + 2 sqrt(6) + 2 sqrt(10) + 2 sqrt(15))`. A cube root of `a + b sqrt(c)` is denested by the Cardano criterion (`(2 + sqrt(5))^(1/3) = (1 + sqrt(5))/2`). The sign is chosen so that the result is the principal value: `sqrt(3 - 2 sqrt(2)) = sqrt(2) - 1`.
- A result is kept only when it is exactly the same number (squared or cubed in the field, the principal branch fixed by a 70-digit evaluation, and compared with FLINT qqbar) and has no more leaves than the input. `sqrt(1 + sqrt(2))` and `sqrt(2 + sqrt(3))` stay. Radicands with symbols are left alone. Not covered: Ramanujan's cube-root identities that leave the base field, and fourth and higher roots of a nested radical.

## Examples

### Basic examples

```python
denest_radicals(parse('sqrt(3 + 2*sqrt(2))'))
```
```text
= sqrt(2) + 1
```

```python
denest_radicals(parse('sqrt(3 - 2*sqrt(2))'))
```
```text
= sqrt(2) - 1
```

```python
denest_radicals(parse('sqrt(12 + 2*sqrt(35))'))
```
```text
= sqrt(5) + sqrt(7)
```

```python
denest_radicals(parse('(2 + sqrt(5))^(1/3)'))
```
```text
= (sqrt(5) + 1) / 2
```

```ws
denest(sqrt(5 + 2*sqrt(6)))
```
```text
sqrt(2) + sqrt(3)
```

### Cases that do not denest

```python
denest_radicals(parse('sqrt(1 + sqrt(2))'))
```
```text
= sqrt(sqrt(2) + 1)
```

```python
denest_radicals(parse('sqrt(2 + sqrt(3))'))
```
```text
= sqrt(sqrt(3) + 2)
```

### In simplify

```python
simplify(parse('sqrt(3 + 2*sqrt(2))'))
```
```text
= sqrt(2) + 1
```

```python
simplify(parse('sqrt(3 + 2*sqrt(2))'), denest=False)
```
```text
= sqrt(2 * sqrt(2) + 3)
```

## Returns

expression

## Related functions

[`rationalize_denominator`](rationalize_denominator.md) · [`simplify`](simplify.md) · [`root_reduce`](root_reduce.md)

## Guides

[Radicals and Gamma ratios in simplify](guide-simplification-radicals-gamma.md)
