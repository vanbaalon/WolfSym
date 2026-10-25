# rational

> `rational(p, q)`  
> the normalised exact fraction p/q of two integers.
>
> `rational(p)`  
> the integer p.

*Module:* `wolfsymb`

## Details

- The result is reduced with a positive denominator. `q = 0` raises `DivisionByZeroError` (also a `ZeroDivisionError`).
- Both arguments must be integers (Python ints or integer expressions); a `Fraction` argument raises `TypeError` (use `number(Fraction(...))`).
- FacetIR: the `rat` atom `p/q` (Core and Object), `rat(p, q)` (Strict), `p/q` (Surface). Mathematica: `Rational[p, q]`.

## Examples

### Basic examples

```python
rational(6, -4)
```
```text
= -3/2
```

```python
x**rational(1, 3)
```
```text
= x^(1/3)
```

### Scope

```python
to_text(rational(1, 3), 'strict'), to_text(rational(1, 3), 'fullform')
```
```text
= ('rat(1, 3)', 'Rational[1, 3]')
```

### Possible issues

```python
# raises
rational(1, 0)
```
```text
! DivisionByZeroError: division by zero
```

```python
# raises
rational(Fraction(1, 2), 3)
```
```text
! TypeError: rational(p, q) needs integers
```

In Python, 1/3 is a float; write rational(1, 3) or Fraction(1, 3):


```python
x**rational(1, 3) == x**Fraction(1, 3)
```
```text
= True
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `context` | Context \| None | `None` | the Context to build in (None: the default context) |

## Related functions

[`number`](number.md) · [`Expr.to_python`](Expr.to_python.md) · [`sqrt`](sqrt.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
