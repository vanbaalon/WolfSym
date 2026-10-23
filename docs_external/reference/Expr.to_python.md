# Expr.to_python

> `e.to_python()`  
> the value of a real rational number as a Python `int` or `Fraction`.
>
> `int(e)`  
> the value of an integer as a Python `int`.

*Module:* `wolfsymb`

## Details

- Raises `TypeError` for non-numbers and for non-real numbers (use `to_text` or `.args` for Gaussian rationals).
- Exact: big integers and fractions are converted without rounding.
- For numerical values of non-number expressions use `evaluate`.

## Examples

### Basic examples

```python
repr(rational(6, 4).to_python())
```
```text
= Fraction(3, 2)
```

```python
int(number(2)**100)
```
```text
= 1267650600228229401496703205376
```

### Possible issues

```python
# raises
(1 + I).to_python()
```
```text
! TypeError: not a real number
```

```python
# raises
x.to_python()
```
```text
! TypeError: not a number
```

## Related functions

[`number`](number.md) · [`rational`](rational.md) · [`evaluate`](evaluate.md) · [`Expr`](Expr.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
