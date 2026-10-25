# number

> `number(n)`  
> the exact integer `n`.
>
> `number(Fraction(p, q))`  
> the exact rational p/q.
>
> `number(value, context=ctx)`  
> the number in the context `ctx`.

*Module:* `wolfsymb`

## Details

- Numbers are exact elements of Q(i), stored as pairs of reduced FLINT rationals; integers have arbitrary size.
- Python floats and complex numbers are never converted: they raise `ExactnessError`. Write `rational(3, 2)` or `Fraction(3, 2)` for 1.5, and use `I` for the imaginary unit.
- An existing `Expr` is returned unchanged. Python ints in arithmetic with expressions are converted automatically, so `number` is needed mainly to start from a number (`number(2)**100`).
- Mathematica: integers and `Rational[p, q]`; `Complex[a, b]` is `a + b*I`.

## Examples

### Basic examples

```python
number(3)
```
```text
= 3
```

```python
number(Fraction(6, 4))
```
```text
= 3/2
```

```python
number(2)**100
```
```text
= 1267650600228229401496703205376
```

### Scope

```python
number(Fraction(1, 3)) + 2*I
```
```text
= 1/3 + 2 * I
```

```python
1 / (1 + I)
```
```text
= 1/2 - 1/2 * I
```

### Properties and relations

```python
number(Fraction(3, 4)) == rational(3, 4)
```
```text
= True
```

```python
repr(rational(3, 4).to_python())
```
```text
= Fraction(3, 4)
```

### Possible issues

```python
# raises
number(1.5)
```
```text
! ExactnessError: Python floats and complex numbers are not converted to exact numbers; use rational(p, q) or I
```

```python
# raises
number(2 + 3j)
```
```text
! ExactnessError: Python floats and complex numbers are not converted to exact numbers; use rational(p, q) or I
```

Plain Python numbers stay Python numbers until they meet an Expr:


```python
type(2**-1), number(2)**-1
```
```text
= (<class 'float'>, 1/2)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `context` | Context \| None | `None` | the Context to build in (None: the default context) |

## Algorithms and credits

- The canonical order depends only on node kind, names, numeric values and structure (never on
  addresses, hash values or declaration order). Terms of a sum are sorted graded-lexicographically,
  highest total degree first (the graded orders of D. Cox, J. Little, D. O'Shea, *Ideals, Varieties,
  and Algorithms*, Springer).
- A cheap normal form applied by every constructor is the classical *automatic simplification* of
  computer algebra systems (J. S. Cohen, *Computer Algebra and Symbolic Computation: Elementary
  Algorithms*, A K Peters 2002).
- Exact numbers are pairs of reduced FLINT rationals (`fmpq`): [FLINT](https://flintlib.org),
  W. B. Hart et al.; integer radicands are split with FLINT's `fmpz_factor`.

## Related functions

[`rational`](rational.md) · [`I`](I.md) · [`Expr.to_python`](Expr.to_python.md) · [`evaluate`](evaluate.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
