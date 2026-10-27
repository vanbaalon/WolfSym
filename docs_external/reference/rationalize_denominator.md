# rationalize_denominator

> `rationalize_denominator(expr, symbolic=False, report=False)`  
> write numeric algebraic denominators over a rational denominator.

*Module:* `wolfsymb.denest`

## Details

- Numeric subexpressions built from rationals, I, sums, products, integer powers and rational powers of positive rationals are written in the power basis of Q(radicals, i): `(c0 + c1 m1 + ...)/D` with an integer D. The inverse of the denominator is found by linear algebra over Q on the power basis, so any number of radicals, cube and higher roots, and I are covered, and the numerator is expanded in the same field: `(sqrt(2)+1)/(sqrt(2)-1)` is `3 + 2 sqrt(2)` and `1/(sqrt(2)-1) + 1/(sqrt(2)+1)` is `2 sqrt(2)`.
- With `symbolic=True` a sum with square-root terms in a denominator is multiplied by its conjugate (repeatedly): `1/(sqrt(x)+sqrt(y)) -> (sqrt(x)-sqrt(y))/(x-y)`. The new denominator can vanish where the original did not, so `report=True` lists `new_denominator != 0`.
- `simplify` does the numeric part always (option `rationalize`: None or 'numeric' default, True or 'always' adds the symbolic part, False turns it off).

## Examples

### Basic examples

```python
rationalize_denominator(parse('1/(1 + sqrt(2))'))
```
```text
= sqrt(2) - 1
```

```python
rationalize_denominator(parse('1/(sqrt(2) + sqrt(3) + sqrt(5))'))
```
```text
= (3 * sqrt(2) - sqrt(2) * sqrt(3) * sqrt(5) + 2 * sqrt(3)) / 12
```

```python
rationalize_denominator(parse('1/(1 + I*sqrt(3))'))
```
```text
= (1 - I * sqrt(3)) / 4
```

```ws
rationalizeDenominator(1/(1 + 2^(1/3)))
```
```text
(2^(2/3) - 2^(1/3) + 1) / 3
```

### Cube roots and combined fractions

```python
rationalize_denominator(parse('1/(2^(2/3) + 2^(1/3) + 1)'))
```
```text
= 2^(1/3) - 1
```

```python
rationalize_denominator(parse('1/(sqrt(2) - 1) + 1/(sqrt(2) + 1)'))
```
```text
= 2 * sqrt(2)
```

### Symbolic radicals

```python
rationalize_denominator(parse('1/(sqrt(x) + sqrt(y))'), symbolic=True, report=True)
```
```text
= {'value': (sqrt(x) - sqrt(y)) / (x - y), 'conditions': [0 != x - y]}
```

```python
simplify(parse('1/(a + sqrt(b))'), rationalize=True)
```
```text
= (a - sqrt(b)) / (a^2 - b)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `symbolic` | bool | `False` | With ``symbolic=True`` sums of square roots with symbols in a denominator are multiplied by the conjugate (``1/(sqrt(x)+sqrt(y)) -> (sqrt(x)-sqrt(y))/(x-y)``). |
| `report` | bool | `False` | ``report=True`` returns ``{"value", "conditions"}`` where the conditions are the nonvanishing of each new denominator. >>> from wolfsymb import parse >>> rationalize_denominator(parse("1/(1+sqrt(2))")) sqrt(2) - 1 |

## Returns

expression, or {'value', 'conditions'} with report=True

## Related functions

[`denest_radicals`](denest_radicals.md) · [`simplify`](simplify.md) · [`root_reduce`](root_reduce.md)

## Guides

[Radicals and Gamma ratios in simplify](guide-simplification-radicals-gamma.md)
