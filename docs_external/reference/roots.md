# roots

> `roots(p, x, radicals=True)`  
> all roots of the polynomial p in x with multiplicities, exact, in root order.

*Module:* `wolfsymb.algebraic`

## Details

- Factors of degree 1 give rationals, degree 2 radicals, degrees 3 and 4 Cardano and Ferrari radicals (each checked exactly against the root; a formula with more than 700 leaves is replaced by the root object), and every other irreducible factor gives `root` objects. `radicals=False` gives root objects for degrees 3 and 4 as well. In scripts: `roots(p, x)` returns the roots, and `solve(eq, x, "radicals" -> false)` the same switch for `solve`.
- The roots of a polynomial are numbered as Mathematica's Root: real roots first in increasing order, then the non-real roots by real part and then imaginary part, so a conjugate pair is consecutive and the root with negative imaginary part comes first.

## Examples

### Basic examples

```python
[to_facet(r) for r, m in roots(x**5 - x + 1, x)][:2]
```
```text
= ['root(x^5 - x + 1, 1)', 'root(x^5 - x + 1, 2)']
```

```python
[to_facet(r) for r, m in roots(x**3 - 2, x)]
```
```text
= ['2^(1/3)', '2^(1/3) * (-1/2 * I * sqrt(3) - 1/2)', '2^(1/3) * (1/2 * I * sqrt(3) - 1/2)']
```

```ws
solve(x^5 - x + 1 = 0, x)
```
```text
{{x -> root(x^5 - x + 1, 1)}, {x -> root(x^5 - x + 1, 2)}, {x -> root(x^5 - x + 1, 3)}, {x -> root(x^5 - x + 1, 4)}, {x -> root(x^5 - x + 1, 5)}}
```

### Options

```python
[to_facet(r) for r, m in roots(x**3 + x + 1, x, radicals=False)]
```
```text
= ['root(x^3 + x + 1, 1)', 'root(x^3 + x + 1, 2)', 'root(x^3 + x + 1, 3)']
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `radicals` | bool | `True` | Factors of degree 1 give rationals, degree 2 radicals, degree 3 and 4 give Cardano/Ferrari radicals (checked exactly; a formula over 700 leaves is replaced by the root object) unless ``radicals=False``, and every other irreducible factor gives ``root`` objects. >>> from wolfsymb import symbol >>> x = symbol("x") >>> [to_facet(r) for r, m in roots(x**5 - x + 1, x)][0] 'root(x^5 - x + 1, 1)' |
| `context` |  | `None` | the Context to build in (None: the default context) |

## Returns

list of (root, multiplicity)

## Errors

- `E_UNSUPPORTED_DOMAIN`: the expression is not algebraic (a symbol, pi, exp(1), a non-rational power), the polynomial has no rational coefficients, the index is out of range, or a result would exceed the degree limit 512

## Related functions

[`root`](root.md) · [`solve`](solve.md)

## Guides

[Algebraic numbers and root objects](guide-algebraic-numbers.md)
