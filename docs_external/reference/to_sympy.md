# to_sympy

> `to_sympy(e)`  
> the expression as a SymPy expression.

*Module:* `wolfsymb`

## Details

- Converts numbers (Gaussian rationals to `a + b*I`), symbols (by name), `pi`, `EulerGamma`, sums, products, powers, the built-in functions (`Gamma` → `gamma`, `stieltjesGamma` → `stieltjes`, …) and user functions (`Function(name)`).
- Derivatives of user functions become `Derivative(f(x), x)` at distinct symbol arguments, and `Subs(Derivative(...), ...)` elsewhere.
- Heads SymPy does not know (`mzv`, `eta`, `hpl`, …) become undefined SymPy functions of the same name, which `from_sympy` reads back. The noncommutative product becomes a product of noncommutative symbols.
- Symbol assumptions are not transferred. SymPy evaluates on construction, so the SymPy form may differ from the WolfSymb one (never the value).
- Requires SymPy (optional dependency).

## Examples

### Basic examples

```python
to_sympy((x + 1)**2/(y - 2) + pi*sin(x) - I*x/3)
```
```text
= -I*x/3 + (x + 1)**2/(y - 2) + pi*sin(x)
```

```python
type(to_sympy(x))
```
```text
= <class 'sympy.core.symbol.Symbol'>
```

### Scope

```python
to_sympy(gamma(x) + EulerGamma + E)
```
```text
= gamma(x) + EulerGamma + E
```

```python
to_sympy(diff(f(x), x)), to_sympy(substitute(diff(f(x), x), {x: 0}))
```
```text
= (Derivative(f(x), x), Subs(Derivative(f(_xi0), _xi0), _xi0, 0))
```

```python
to_sympy(zeta(3) + zeta(3, 5))
```
```text
= mzv(3, 5) + zeta(3)
```

### Properties and relations

```python
e = (x + 1)**2/(y - 2) + sin(x)
from_sympy(to_sympy(e)) == e
```
```text
= True
```

## Algorithms and credits

- [SymPy](https://www.sympy.org): A. Meurer et al., *SymPy: symbolic computing in Python*, PeerJ
  Comput. Sci. 3:e103 (2017), [doi:10.7717/peerj-cs.103](https://doi.org/10.7717/peerj-cs.103).
  SymPy is an optional dependency, imported only when these functions are called.

## Related functions

[`from_sympy`](from_sympy.md) · [`to_form`](to_form.md) · [`to_mathematica`](to_mathematica.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
