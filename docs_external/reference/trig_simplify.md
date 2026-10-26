# trig_simplify

> `trig_simplify(expr)`  
> the smallest of the expression, its expansion and its reduction; 0 for an identity.

*Module:* `wolfsymb`

## Details

- Measured by leaf count. `simplify` calls it when its result contains trigonometric functions.
- A constant function is recognised: its value at π/3, π/4 or 1/3 (when exact) is tested by `trig_identity`, so sec(x)² − tan(x)² gives 1. sec, csc, cot and the hyperbolic reciprocals are understood (through exponentials).

## Examples

### Basic examples

```python
trig_simplify(cos(x)**4 - sin(x)**4)
```
```text
= cos(2 * x)
```

```python
trig_simplify(2*sin(x)*cos(x))
```
```text
= sin(2 * x)
```

```python
trig_simplify(sin(x)**2 + cos(x)**2 + sin(2*x) - 2*sin(x)*cos(x))
```
```text
= 1
```

### Scope

```python
trig_simplify(sec(x)**2 - tan(x)**2)
```
```text
= 1
```

### Scripts

```ws
trigSimplify(sin(x)^2 + cos(x)^2)
```
```text
1
```

## Related functions

[`simplify`](simplify.md) · [`trig_expand`](trig_expand.md) · [`trig_reduce`](trig_reduce.md)

## Guides

[Trigonometric identities](guide-trigonometry.md)
