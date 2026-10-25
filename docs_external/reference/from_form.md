# from_form

> `from_form(text)`  
> the expression in FORM output `F = expression;` (or a bare expression).
>
> `from_form(text, context=ctx)`  
> builds it in the context `ctx`.

*Module:* `wolfsymb`

## Details

- Strips the `name =` prefix and the final `;`, joins lines, maps `i_` → `I` and `pi_` → `pi`, and reads the rest as FacetIR Surface (so unknown functions are declared on the fly).
- Exact rational coefficients (`1/2*x`) are read exactly.

## Examples

### Basic examples

```python
from_form('F = 2*x*y + i_*pi_ + x^2;')
```
```text
= x^2 + 2 * x * y + I * pi
```

```python
from_form('''   F =
      x^3 + 3*i_*x^2*y - 3*x*y^2
       - i_*y^3;''')
```
```text
= x^3 + 3 * I * x^2 * y - 3 * x * y^2 - I * y^3
```

### Scope

```python
from_form('1/2*x + f(x)^2')
```
```text
= f(x)^2 + x / 2
```

### Properties and relations

```python
e = expand((x + I*y)**3)
from_form('F = ' + to_form(e).split('Local F = ')[1].split(';')[0] + ';') == e
```
```text
= True
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `context` |  | `None` | the Context to build in (None: the default context) |

## Algorithms and credits

- [FORM](https://www.nikhef.nl/~form/): J. A. M. Vermaseren, *New features of FORM*,
  [arXiv:math-ph/0010025](https://arxiv.org/abs/math-ph/0010025) (2000); J. Kuipers, T. Ueda,
  J. A. M. Vermaseren, J. Vollinga, *FORM version 4.0*, Comput. Phys. Commun. 184 (2013),
  [arXiv:1203.6543](https://arxiv.org/abs/1203.6543).

## Related functions

[`to_form`](to_form.md) · [`from_sympy`](from_sympy.md) · [`parse`](parse.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
