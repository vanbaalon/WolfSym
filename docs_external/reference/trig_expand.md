# trig_expand

> `trig_expand(expr)`  
> sin, cos and tan of sums and integer multiples written through sin and cos of the atoms.

*Module:* `wolfsymb`

## Details

- Mathematica: `TrigExpand`.
- Addition formulas for sums, Chebyshev recurrences for integer multiples, tan = sin/cos; multiples of π/2 take exact values; non-integer rational multiples (x/2) stay as they are.

## Examples

### Basic examples

```python
trig_expand(sin(2*x))
```
```text
= 2 * cos(x) * sin(x)
```

```python
trig_expand(cos(x + y))
```
```text
= cos(x) * cos(y) - sin(x) * sin(y)
```

```python
trig_expand(cos(3*x))
```
```text
= 4 * cos(x)^3 - 3 * cos(x)
```

### Scope

```python
trig_expand(sin(x + pi/2))
```
```text
= cos(x)
```

```python
trig_expand(tan(x + y))
```
```text
= cos(x) * sin(y) / (cos(x) * cos(y) - sin(x) * sin(y)) + cos(y) * sin(x) / (cos(x) * cos(y) - sin(x) * sin(y))
```

### Scripts

```ws
trigExpand(sin(2 x))
```
```text
2 * cos(x) * sin(x)
```

## Related functions

[`trig_reduce`](trig_reduce.md) · [`trig_simplify`](trig_simplify.md)

## Guides

[Trigonometric identities](guide-trigonometry.md)
