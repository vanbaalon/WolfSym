# to_form

> `to_form(e)`  
> a FORM program that defines `Local F = e;` and prints it.
>
> `to_form(e, name="G")`  
> uses the expression name `G`.

*Module:* `wolfsymb`

## Details

- The program declares the free symbols (`Symbols ...;`) and the function heads as commuting functions (`CFunctions ...;`), then `Local name = ...;`, `Print;` and `.end`.
- `I` and `pi` are written as FORM's `i_` and `pi_`; the expression is the Surface text without spaces.
- FORM works with polynomials in symbols, with integer powers; denominators other than numbers and symbol powers, fractional powers (`sqrt`) and built-in names that FORM spells differently are written as WolfSymb prints them, so such expressions need adapting before FORM accepts them.

## Examples

### Basic examples

```python
print(to_form(expand((x + I*y)**3) + pi*f(x)))
```
```text
Symbols x,y;
CFunctions f;
Local F = x^3+3*i_*x^2*y-3*x*y^2-i_*y^3+pi_*f(x);
Print;
.end
```

### Scope

```python
print(to_form(x**2 + f(y), name='G'))
```
```text
Symbols x,y;
CFunctions f;
Local G = x^2+f(y);
Print;
.end
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `name` | str | `'F'` | the display name of the result |

## Algorithms and credits

- [FORM](https://www.nikhef.nl/~form/): J. A. M. Vermaseren, *New features of FORM*,
  [arXiv:math-ph/0010025](https://arxiv.org/abs/math-ph/0010025) (2000); J. Kuipers, T. Ueda,
  J. A. M. Vermaseren, J. Vollinga, *FORM version 4.0*, Comput. Phys. Commun. 184 (2013),
  [arXiv:1203.6543](https://arxiv.org/abs/1203.6543).

## Related functions

[`from_form`](from_form.md) · [`to_sympy`](to_sympy.md) · [`to_text`](to_text.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
