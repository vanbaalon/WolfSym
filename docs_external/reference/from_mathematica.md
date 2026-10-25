# from_mathematica

> `from_mathematica(text)`  
> the expression written in Mathematica syntax (InputForm or FullForm).
>
> `from_mathematica(text, symbols=..., context=..., strict=False)`  
> as `parse(text, "mathematica", ...)`.

*Module:* `wolfsymb`

## Details

- Accepts InputForm with implicit multiplication (`2 x y`), FullForm (`Plus[x, Times[2, y]]`), `Rational[p, q]`, `Complex[a, b]`, `E`, `Pi`, `I`, `EulerGamma`, primes `f'[x]`, `Derivative[...]`, and Greek named characters (`\[Alpha]` ↔ `alpha`).
- `D[e, x]`, `D[e, {x, n}]` and `D[e, x, y]` are evaluated (a derivative has no unevaluated form). Other operation heads (`Expand[...]`, `Simplify[...]`) raise `UnsupportedInterchangeError`; use `run(text, "mathematica")` to execute operations.
- Real literals raise `ExactnessError`; unknown heads are declared as user functions unless `strict=True`.
- Only L0 is applied: the result is the WolfSymb normal form of the input, not Mathematica's evaluation.

## Examples

### Basic examples

```python
from_mathematica('x^2 + Sin[x] + 2 x y')
```
```text
= x^2 + 2 * x * y + sin(x)
```

```python
from_mathematica('Plus[x, Times[Rational[1, 3], y]]')
```
```text
= x + y / 3
```

### Scope

```python
from_mathematica("f'[x] + Derivative[2][f][x]")
```
```text
= diff[x](f(x)) + diff[x, x](f(x))
```

```python
from_mathematica('D[Sin[x]^2, {x, 2}]')
```
```text
= 2 * cos(x)^2 - 2 * sin(x)^2
```

```python
from_mathematica('\\[Alpha] + E^x + Pi + MZV[3, 5]')
```
```text
= pi + alpha + exp(x) + zeta(3, 5)
```

### Options

```python
from_mathematica('a + b', symbols={'a': x}, strict=False)
```
```text
= b + x
```

### Possible issues

```python
# raises
from_mathematica('Expand[(x + 1)^2]')
```
```text
! UnsupportedInterchangeError: FacetIR head 'expand' is not supported by this WolfSymb version
```

```python
# raises
from_mathematica('0.5 x')
```
```text
! ExactnessError: real literal '0.5': WolfSymb works with exact numbers; write it as a rational
```

```python
run('Expand[(x + 1)^2]', 'mathematica')
```
```text
= x^2 + 2 * x + 1
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `symbols` | Mapping[str, Expr] \| None | `None` | from_mathematica(text, symbols=..., context=..., strict=False) as `parse(text, "mathematica", ...)`. Options: context=None, strict=False, symbols=None Example: from_mathematica('x^2 + Sin[x] + 2 x y') = x^2 + 2 * x * y + sin(x) More: help('from_mathematica', full=True) |
| `context` | Context \| None | `None` | from_mathematica(text, symbols=..., context=..., strict=False) as `parse(text, "mathematica", ...)`. Options: context=None, strict=False, symbols=None Example: from_mathematica('x^2 + Sin[x] + 2 x y') = x^2 + 2 * x * y + sin(x) More: help('from_mathematica', full=True) |
| `strict` | bool | `False` | from_mathematica(text, symbols=..., context=..., strict=False) as `parse(text, "mathematica", ...)`. Options: context=None, strict=False, symbols=None Example: from_mathematica('x^2 + Sin[x] + 2 x y') = x^2 + 2 * x * y + sin(x) More: help('from_mathematica', full=True) |

## Algorithms and credits

- Mathematica syntax: the Wolfram Language
  [InputForm](https://reference.wolfram.com/language/ref/InputForm.html) and
  [FullForm](https://reference.wolfram.com/language/ref/FullForm.html) (Wolfram Research).

## Related functions

[`to_mathematica`](to_mathematica.md) · [`parse`](parse.md) · [`run`](run.md) · [`set_syntax`](set_syntax.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
