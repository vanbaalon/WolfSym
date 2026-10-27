# power_simplify

> `power_simplify(expr, assumptions=None, powers=True, logs=True)`  
> merge a^n b^n into (a b)^n and sums of logarithms when the bases are positive.

*Module:* `wolfsymb.powsimp`

## Details

- Factors with the same exponent are merged when their bases are positive: positive constants (checked by certified numerical evaluation, so `1 + sqrt(5)` and `1/2` count) or symbols proved positive by `assumptions`. One base of a group may be arbitrary, because `a^n b^n = (a b)^n` holds for every complex `b` and exponent `n` when `a > 0`. A merge is kept only when its leaf count does not exceed that of the factors it replaces, and it is skipped when the kernel would split the power again.
- Sums of logarithms of positive rationals are reduced through the prime factorisation of the arguments, so `log(2) + log(3) - log(6)` is 0 and `log(6) - log(2)` is `log(3)`; the smallest of the single-logarithm form, the prime form and the form with a common rational factor is kept. `log(a) + log(b) - log(c)` becomes `log(a b / c)` for positive a, b, c.
- `simplify` runs this pass on its result (option `powsimp=False` turns it off). Products of numeric radicals with equal exponents are merged by the kernel itself at construction, as Mathematica does: `sqrt(2) sqrt(3) = sqrt(6)`, `2^(1/3) 3^(1/3) = 6^(1/3)`, `sqrt(6) sqrt(10) = 2 sqrt(15)`; powers with different exponents (`sqrt(2) 3^(1/3)`) and negative bases are not merged.

## Examples

### Basic examples

```python
power_simplify(parse('(1/2)^n*(1 + sqrt(5))^n'))
```
```text
= (sqrt(5) / 2 + 1/2)^n
```

```python
power_simplify(parse('log(2) + log(3) - log(6)'))
```
```text
= 0
```

```python
power_simplify(parse('log(6) - log(2)'))
```
```text
= log(3)
```

```ws
powerSimplify(log(2) + log(3))
```
```text
log(6)
```

### Under assumptions

```python
power_simplify(parse('sqrt(x)*sqrt(y)'))
```
```text
= sqrt(x) * sqrt(y)
```

```python
power_simplify(parse('sqrt(x)*sqrt(y)'), ['x > 0', 'y > 0'])
```
```text
= sqrt(x * y)
```

```python
power_simplify(parse('log(x) + log(y)'), assumptions=['x > 0', 'y > 0'])
```
```text
= log(x * y)
```

### Switching one family off

```python
power_simplify(parse('(1/2)^n*(1 + sqrt(5))^n + log(2) + log(3)'), logs=False)
```
```text
= log(2) + log(3) + (sqrt(5) / 2 + 1/2)^n
```

```python
power_simplify(parse('(1/2)^n*(1 + sqrt(5))^n + log(2) + log(3)'), powers=False)
```
```text
= (1/2)^n * (sqrt(5) + 1)^n + log(6)
```

### In simplify

```python
simplify(parse('(1/2)^n*(1 + sqrt(5))^n'))
```
```text
= (sqrt(5) / 2 + 1/2)^n
```

```python
simplify(parse('(1/2)^n*(1 + sqrt(5))^n'), powsimp=False)
```
```text
= (1/2)^n * (sqrt(5) + 1)^n
```

```python
parse('sqrt(2)*sqrt(3)*sqrt(5)')
```
```text
= sqrt(30)
```

```python
parse('2^(1/3)*3^(1/3)')
```
```text
= 6^(1/3)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `assumptions` |  | `None` | Merge ``a^n b^n`` and sums of logarithms whose bases are positive (constants, or proved by ``assumptions``). Public entry point of ``wolfsymb.powsimp.powsimp``; ``assumptions`` is anything ``Assumptions`` accepts. |
| `powers` | bool | `True` |  |
| `logs` | bool | `True` |  |

## Returns

expression

## Related functions

[`simplify`](simplify.md) · [`denest_radicals`](denest_radicals.md) · [`gamma_simplify`](gamma_simplify.md)

## Guides

[Radicals and Gamma ratios in simplify](guide-simplification-radicals-gamma.md)
