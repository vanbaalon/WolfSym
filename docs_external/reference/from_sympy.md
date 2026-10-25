# from_sympy

> `from_sympy(s)`  
> a SymPy expression (or a string SymPy can sympify) as a WolfSymb expression.
>
> `from_sympy(s, context=ctx)`  
> builds it in the context `ctx`.

*Module:* `wolfsymb`

## Details

- Converts integers, rationals, `I`, `pi`, `E` (to `exp(1)`), `EulerGamma`, symbols, sums, products, powers, the supported built-in functions, undefined functions (declared with their arity), `Derivative` and `Subs`.
- Floats raise `ExactnessError`; other SymPy objects (`oo`, special functions outside the vocabulary, matrices) raise `ValueError`.
- SymPy assumptions are dropped (`Symbol('x', positive=True)` becomes the plain symbol `x`).
- Sums and products are built in one step with `add` and `mul`.

## Examples

### Basic examples

```python
import sympy as sp
from_sympy(sp.sympify('x**2 + sin(x) + gamma(y)/3 + pi + E + I'))
```
```text
= x^2 + pi + Gamma(y) / 3 + exp(1) + sin(x) + I
```

```python
from_sympy('sqrt(8)*x')
```
```text
= 2 * sqrt(2) * x
```

### Scope

```python
from_sympy(sp.Function('chi')(sp.Symbol('x')).diff(sp.Symbol('x')))
```
```text
= diff[x](chi(x))
```

```python
from_sympy(sp.Rational(1, 3)*sp.Symbol('t', positive=True)).args[1].assumptions
```
```text
= 0
```

### Possible issues

```python
# raises
from_sympy(sp.Float(1.5)*sp.Symbol('x'))
```
```text
! ExactnessError: from_sympy: floating-point numbers are not exact; use Rational
```

```python
# raises
from_sympy(sp.besselj(0, sp.Symbol('x')))
```
```text
= besselJ(0, x)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `context` |  | `None` | the Context to build in (None: the default context) |

## Algorithms and credits

- [SymPy](https://www.sympy.org): A. Meurer et al., *SymPy: symbolic computing in Python*, PeerJ
  Comput. Sci. 3:e103 (2017), [doi:10.7717/peerj-cs.103](https://doi.org/10.7717/peerj-cs.103).
  SymPy is an optional dependency, imported only when these functions are called.

## Related functions

[`to_sympy`](to_sympy.md) · [`from_form`](from_form.md) · [`from_mathematica`](from_mathematica.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
