# substitute

> `substitute(e, {s1: v1, s2: v2, ...})`  
> replaces the symbols s1, s2, … by v1, v2, … simultaneously.

*Module:* `wolfsymb`

## Details

- Keys must be symbols; values are expressions or exact Python numbers. All replacements happen at once (`{x: y, y: x}` swaps), and the result is rebuilt through L0, so exact values propagate (`sin(pi) → 0`, `exp(0) → 1`).
- Substituting a value that makes a denominator zero raises `DivisionByZeroError`.
- Derivatives of user functions evaluated at a point become `fderiv(f, seq{...}, point)`.
- A non-symbol key raises `UnsupportedDomainError` (use `replace` for subtrees); `simultaneous=False` is not supported. String keys are not accepted.
- Mathematica: `e /. {x -> v1, y -> v2}` restricted to symbols; SymPy: `e.subs({...}, simultaneous=True)`.

## Examples

### Basic examples

```python
substitute(x**2 + y, {x: 2})
```
```text
= y + 4
```

```python
substitute(x**2 + y, {x: y, y: x})
```
```text
= y^2 + x
```

### Scope

```python
substitute(sin(x) + exp(x*y), {x: pi, y: 0})
```
```text
= 1
```

```python
substitute(diff(f(x), x), {x: 0})
```
```text
= f'(0)
```

```python
substitute(x/(x + y), {y: Fraction(1, 2)})
```
```text
= x / (x + 1/2)
```

### Options

```python
substitute(x + y, {x: y, y: x}, simultaneous=True)
```
```text
= x + y
```

### Applications

Exact evaluation at a rational point:


```python
substitute((x**3 - 1)/(x - 1), {x: Fraction(2, 3)})
```
```text
= 19/9
```

### Properties and relations

replace works on any subtree; substitute only on symbols:


```python
replace(x*y + sin(x*y), x*y, z)
```
```text
= z + sin(z)
```

### Possible issues

```python
# raises
substitute(1/x, {x: 0})
```
```text
! DivisionByZeroError: 0 raised to a negative power
```

```python
# raises
substitute(x*y, {x*y: z})
```
```text
! UnsupportedDomainError: substitute replaces symbols only; use replace for subtrees
```

```python
# raises
substitute(x + y, {'x': 1})
```
```text
! TypeError: expected a WolfSymb expression or an exact Python number
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `simultaneous` | bool | `True` | Must be True (default): all replacements are applied at once, and False raises UnsupportedDomainError because sequential substitution is not implemented. |

## Related functions

[`replace`](replace.md) · [`replace_at`](replace_at.md) · [`free_symbols`](free_symbols.md) · [`evaluate`](evaluate.md) · [`evaluate_mod`](evaluate_mod.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
