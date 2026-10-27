# polynomial_reduce

> `polynomial_reduce(f, polys, gens)`  
> (quotients, remainder) of the division of f by the list polys, in lex order.
>
> `polynomial_reduce(f, polys, gens, order='degrevlex')`  
> in the monomial order "lex", "deglex" or "degrevlex".
>
> `polynomial_reduce(f, polys, gens, groebner=True)`  
> divides by the reduced Gröbner basis of polys (a unique normal form); the basis is returned as a third item.

*Module:* `wolfsymb`

## Details

- Mathematica: `PolynomialReduce[f, polys, gens]`.
- f = Σ qᵢ·polysᵢ + r, and no term of r is divisible by the leading term of any polysᵢ (the multivariate division algorithm; the quotients depend on the order of polys). The first generator is the largest in the monomial order.
- Every symbol of the input must be among `gens` (rational coefficients); other symbols are an error.
- With `groebner=True` the divisors are first replaced by their reduced Gröbner basis (`groebner_basis`, F4); the remainder is then the normal form of f modulo the ideal, zero exactly for ideal members. The quotients refer to the basis elements, not to the original polys.

## Examples

### Basic examples

```python
polynomial_reduce(x**2*y + x*y**2 + y**2, [x*y - 1, y**2 - 1], [x, y])
```
```text
= ([x + y, 1], x + y + 1)
```

### Options

```python
polynomial_reduce(x**2*y + x*y**2 + y**2, [x*y - 1, y**2 - 1], [x, y], order='degrevlex')
```
```text
= ([x + y, 1], x + y + 1)
```

```python
polynomial_reduce(x**3 + y**3, [x*y - 1, x**2 - y], [x, y], groebner=True)
```
```text
= ([y^4 + x * y^2 + x^2, y^3 + 2], 2, [x - y^2, y^3 - 1])
```

### Properties and relations

The identity f = sum(q g) + r:


```python
f, gs = x**3*y + y**2, [x*y - 1, y**2 + x]
qs, r = polynomial_reduce(f, gs, [x, y])
expand(f - r - sum(q*g for q, g in zip(qs, gs)))
```
```text
= 0
```

Ideal members have normal form zero:


```python
polynomial_reduce(expand((x + 1)*(x*y - 1) + y*(y**2 + x)), [x*y - 1, y**2 + x], [x, y], groebner=True)[1]
```
```text
= 0
```

### Possible issues

```python
# raises: every symbol must be a generator
polynomial_reduce(a*x, [x], [x])
```
```text
! UnsupportedDomainError: polynomial_reduce: every symbol must be in gens, not a
```

### Scripts

```ws
polynomialReduce(x^2 y + x y^2 + y^2, {x y - 1, y^2 - 1}, {x, y}, order -> "degrevlex")
```
```text
{{x + y, 1}, x + y + 1}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `order` | str | `'lex'` | monomial order: 'lex', 'deglex' or 'degrevlex' |
| `groebner` | bool | `False` | reduce by the Gröbner basis of polys; returns (quotients, remainder, basis) |

## Returns

(quotients, remainder), plus the basis with groebner=True

## Errors

- `E_DOMAIN`: a symbol outside gens, a zero divisor, or non-rational coefficients

## Algorithms and credits

- FLINT's `fmpq_mpoly_divrem_ideal` (division algorithm, FLINT, *Fast Library for Number Theory* (W. Hart, F. Johansson, D. Schultz and contributors), [flintlib.org](https://flintlib.org/doc/)). K. O. Geddes, S. R. Czapor, G. Labahn, *Algorithms for Computer Algebra*, Kluwer (1992); J. von zur Gathen, J. Gerhard, *Modern Computer Algebra*, 3rd ed., Cambridge University Press (2013). The normal form uses `groebner_basis`.

## Related functions

[`groebner_basis`](groebner_basis.md) · [`polynomial_quotient_remainder`](polynomial_quotient_remainder.md) · [`ideal_dimension`](ideal_dimension.md)

## Guides

[Polynomial toolkit: division, gcd, subresultants, square-free parts, decomposition, root isolation](guide-polytools.md)
