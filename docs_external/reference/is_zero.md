# is_zero

> `is_zero(expr, seconds=20.0)`  
> True, False or None for expr == 0 by an exact ladder.
>
> `zero_test(expr, seconds=20.0)`  
> (value, rung) with the step that decided.

*Module:* `wolfsymb.zerotest`

## Details

- The ladder: structure and rational canonical form, the exponential form of trigonometric functions, exact algebraic numbers (nested radicals and `root` objects), Calcium (`ca_t`) for constants built from rationals, i, pi, exp, log, trigonometric functions, Gamma, radicals and algebraic numbers, and finally an Arb enclosure that can only prove non-zero. A ball containing zero gives None, never True. In scripts `isZero(e)` and `equivalent(a, b)` use the same ladder (the Python `equivalent` in `wolfsymb.api` is the older entry with witnesses).
- `zerotest.equivalent(a, b)` is `is_zero(a - b)`.

## Examples

### Basic examples

```python
is_zero(parse('log(2) + log(3) - log(6)'))
```
```text
= True
```

```python
is_zero(parse('exp(I*pi) + 1'))
```
```text
= True
```

```python
is_zero(parse('sqrt(2) + sqrt(3) - sqrt(5 + 2*sqrt(6))'))
```
```text
= True
```

```ws
isZero(log(2) + log(3) - log(6))
```
```text
true
```

```python
# seconds: after the budget the answer is None (unknown):
is_zero(parse('pi - 355/113'), seconds=5)
```
```text
= False
```

### Certified non-zero

```python
is_zero(parse('pi - 355/113'))
```
```text
= False
```

```python
is_zero(parse('exp(pi*sqrt(163)) - 640320^3 - 744'))
```
```text
= False
```

```python
zero_test(parse('log(sqrt(2)+1) + log(sqrt(2)-1)'))
```
```text
= (True, 'calcium')
```

### Unknown

```python
is_zero(parse('x + y'))
```
```text
= False
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `seconds` | float \| None | `20.0` |  |

## Returns

True, False or None (script: true, false or Unknown)

## Related functions

[`simplify_modulo`](simplify_modulo.md) · [`root_reduce`](root_reduce.md) · [`simplify`](simplify.md)

## Guides

[Simplification modulo equations and zero recognition](guide-simplification-modulo-zero.md)
