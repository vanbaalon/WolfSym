# trig_identity

> `trig_identity(lhs, rhs=0)`  
> `True` when lhs = rhs follows from the exponential forms, else `None` (undecided here).

*Module:* `wolfsymb`

## Details

- The step `equivalent` uses for trigonometric expressions. `None` is not a refutation; `equivalent` refutes with a witness point.

## Examples

### Basic examples

```python
trig_identity(sin(2*x), 2*sin(x)*cos(x))
```
```text
= True
```

```python
trig_identity(cosh(x)**2 - sinh(x)**2, 1)
```
```text
= True
```

```python
trig_identity(sin(x)**2 * cos(x)**2, (1 - cos(4*x))/8)
```
```text
= True
```

```python
trig_identity(sin(x), cos(x))
```

### Options

```python
trig_identity(sin(x)**2, 1 - cos(x)**2)
```
```text
= True
```

```python
trig_identity(sin(x)**2 + cos(x)**2, rhs=1)
```
```text
= True
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `rhs` |  | `0` | Right-hand side of the identity lhs = rhs (expression, default 0); the test is whether lhs - rhs vanishes after rewriting the trigonometric and exponential functions in exponential form. |

## Algorithms and credits

- **Decision procedure:** every sin, cos, tan, sinh, cosh, tanh and exp of an argument that is a Q(i)-linear
  combination of monomials (x, x², log x, …) plus a constant is written through variables exp(m/L) and exp(i m/L) per
  monomial m (L clears the denominators); multiples of iπ/2 take their exact values. The difference becomes a
  rational function of the variables and the symbols; its canonical form is zero exactly when the substituted
  expression vanishes, which proves the identity (the substitution respects every operation). A nonzero form is not
  used as a refutation: `equivalent` refutes only with a witness point.

## Related functions

[`equivalent`](equivalent.md) · [`trig_simplify`](trig_simplify.md)

## Guides

[Trigonometric identities](guide-trigonometry.md)
