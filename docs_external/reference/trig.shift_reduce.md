# trig.shift_reduce

> `trig.shift_reduce(expr, facts=None)`  
> sin, cos, tan, cot, sec, csc with multiples of π/2 in the argument removed.

*Module:* `wolfsymb.trig`

## Details

- `simplify` applies it. A rational multiple of π in the argument is reduced modulo π/2; a part that is an integer multiple of π under the integer facts gives the sign (-1)^n for sin, cos, sec, csc and nothing for tan, cot.
- Without the integer fact the symbolic part is left alone. A result that would be larger is not used.

## Examples

### Basic examples

```python
# facts: integer facts give the sign (-1)^n:
shift_reduce(parse('sin(x + n*pi)'), facts=Assumptions(['element(n, integers)']))
```
```text
= (-1)^n * sin(x)
```

```python
shift_reduce(tan(x + pi))
```
```text
= tan(x)
```

```python
shift_reduce(sin(x + pi/2))
```
```text
= cos(x)
```

```python
shift_reduce(cos(x - 3*pi/2))
```
```text
= -sin(x)
```

### Scope

```python
simplify(cos(n*pi), assumptions='element(n, Integers)')
```
```text
= (-1)^n
```

```python
simplify(cos(2*n*pi + x), assumptions='element(n, Integers)')
```
```text
= cos(x)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `facts` |  | `None` | A rational part of the pi-terms is reduced modulo pi/2 (``sin(x + pi/2)`` -> ``cos(x)``, ``tan(x + pi)`` -> ``tan(x)``); a part that is an integer multiple of pi under ``facts`` (an ``Assumptions``) gives the sign ``(-1)^n`` (``cos(n pi)`` -> ``(-1)^n``, ``cos(2 n pi + x)`` -> ``cos(x)``). |

## Algorithms and credits

- **Angle reduction:** the quarter-turn table sin(y + hπ/2), cos(y + hπ/2), ... is the reduction of Fu, Zhong, Zeng
  (2006); an integer multiple of π in the argument is a period or antiperiod, (-1)^n, decided from the integer facts
  of the assumption set.

## Related functions

[`simplify`](simplify.md) · [`trig_expand`](trig_expand.md)

## Guides

[Trigonometric identities](guide-trigonometry.md)
