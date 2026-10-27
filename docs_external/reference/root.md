# root

> `root(poly, k)`  
> the k-th root of the polynomial poly (rational coefficients, one variable), as an exact algebraic number.

*Module:* `wolfsymb.algebraic`

## Details

- The roots of a polynomial are numbered as Mathematica's Root: real roots first in increasing order, then the non-real roots by real part and then imaginary part, so a conjugate pair is consecutive and the root with negative imaginary part comes first.
- poly need not be irreducible: it is factored and its distinct roots are counted together. The result is canonical: its coefficients are those of the irreducible factor, primitive with positive leading coefficient, so equal numbers give equal expressions. It prints as `root(k, c0, ..., cn)` in the kernel and in scripts (also accepted as input); `to_facet` gives `root(x^5 - x + 1, 1)` and `to_mathematica` gives `Root[#^5-#+1&, 1]`.
- Arithmetic on roots stays symbolic (`root(...) + 1` is an ordinary sum); `root_reduce` evaluates it exactly. `N(e, digits)` returns a certified enclosure. Serialisation: `to_cbor` / `from_cbor`, and the kernel's own `serialize`.

## Examples

### Basic examples

```python
r = root(x**5 - x + 1, 1)
```

```python
to_facet(r)
```
```text
= root(x^5 - x + 1, 1)
```

```python
to_mathematica(r)
```
```text
= Root[#^5-#+1&, 1]
```

```python
root_n(r, 15)
```
```text
= -1.16730397826142
```

x names the variable explicitly:


```python
root(x**3 - 2, 1, x=x)
```
```text
= root(x^3 - 2, 1)
```

```ws
print(root(x^3 + x + 1, 2))
print(N(root(x^5 - x + 1, 1), 15))
```
```text
    root(x^3 + x + 1, 2)
    -1.16730397826142
```

### Properties and relations

```python
verify_root(x**5 - x + 1, root(x**5 - x + 1, 3))
```
```text
= True
```

```python
root(x**2 - 2, 2)
```
```text
= root(x^2 - 2, 2)
```

```python
from_cbor(to_cbor(root(x**5 - x + 1, 2))) == root(x**5 - x + 1, 2)
```
```text
= True
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `x` |  | `None` | The k-th root (k from 1, Mathematica's Root order) of the polynomial p with rational coefficients, as an expression: a rational number for a linear factor, otherwise ``root(k, c0, ..., cn)`` of its minimal polynomial. ``p`` is an expression in one variable (``x`` names it when p has several symbols) or a coefficient list (low to high). >>> from wolfsymb import symbol >>> x = symbol("x") >>> to_mathematica(root(x**5 - x + 1, 1)) 'Root[#^5-#+1&, 1]' |
| `context` |  | `None` | the Context to build in (None: the default context) |

## Returns

expression: a rational for a linear factor, otherwise root(k, c0, ..., cn)

## Errors

- `E_UNSUPPORTED_DOMAIN`: the expression is not algebraic (a symbol, pi, exp(1), a non-rational power), the polynomial has no rational coefficients, the index is out of range, or a result would exceed the degree limit 512

## Related functions

[`roots`](roots.md) · [`root_reduce`](root_reduce.md) · [`minimal_polynomial`](minimal_polynomial.md) · [`solve`](solve.md)

## Guides

[Algebraic numbers and root objects](guide-algebraic-numbers.md)
