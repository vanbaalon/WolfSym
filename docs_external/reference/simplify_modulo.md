# simplify_modulo

> `simplify_modulo(expr, equations, variables=None, seconds=30.0)`  
> simplify an expression modulo polynomial, trigonometric and exponential equations.

*Module:* `wolfsymb.modsimp`

## Details

- The equations (strings `"lhs == rhs"`, `eq(lhs, rhs)` expressions, `Equation` objects, pairs, or expressions meaning `expr = 0`) generate an ideal in the polynomial ring whose variables are the symbols and the non-polynomial atoms: `sin(t)` and `cos(t)` become variables with `s^2 + c^2 = 1` (hyperbolic functions with `c^2 - s^2 = 1`), `exp(t)` and `exp(-t)` become `u` and `w` with `u w = 1`, `p/q` powers of positive rationals become `r^q = b^p`, and multiple angles are expanded first. Numerator and denominator are reduced by a Groebner basis (F4) in lex orders with each target variable last and in degrevlex; a denominator that does not reduce to a constant is inverted in the quotient ring when possible.
- The smallest leaf count among the input, the normal forms of all orders, and their factored and collected variants wins, ties going to the input, so the result is never larger than the input: `x^2 + y` modulo `x^2 + y^2 = 1` stays, `x^4 + x^2 + x` modulo `x^3 = 1` is `x (x + 2)`. For two or three symbols the products of pairs are also tried as extra variables (`x^3 + y^3` modulo `x + y = 3` is `27 - 9 x y`). An equation linear in a symbol that occurs in function arguments (`b = 2 a`) is solved and substituted first, so `sin(b) - 2 sin(a) cos(a)` modulo `b = 2 a` is 0. `variables=[...]` forces those variables last in a single lex order and returns that normal form as is. Inconsistent equations raise ValueError; `seconds` is a cooperative time budget after which the input is returned.
- Through `simplify(expr, modulo=eqs)` the result of the ordinary search is reduced. Equation assumptions given as `assumptions=` strings are not supported (the assumption parser accepts predicates only).

## Examples

### Basic examples

```python
simplify_modulo(parse('sin(x)^2'), ['cos(x) == 1/2'])
```
```text
= 3/4
```

```python
simplify_modulo(parse('x^4 + x^2 + x'), ['x^3 == 1'])
```
```text
= x * (x + 2)
```

```python
simplify_modulo(parse('a^3'), ['a^2 == a + 1'])
```
```text
= a^3
```

```ws
simplifyModulo(sin(x)^2, {cos(x) = 1/2})
```
```text
3/4
```

```python
# seconds: a cooperative time budget, after which the input is returned:
simplify_modulo(parse('x^5'), ['x^2 == x + 1'], seconds=5)
```
```text
= x^5
```

### Rational functions

```python
simplify_modulo(parse('(a + 2)/(a^2 + 1)'), ['a^2 == a + 1'])
```
```text
= 1
```

```python
simplify_modulo(parse('x^3 + y^3'), ['x + y == 3'])
```
```text
= 27 - 9 * x * y
```

```python
simplify_modulo(parse('sin(b) - 2*sin(a)*cos(a)'), ['b == 2*a'])
```
```text
= 0
```

```python
simplify_modulo(parse('(x^2 + y)/(x^2 - y)'), ['x^2 + y^2 == 1'])
```
```text
= (x^2 + y) / (x^2 - y)
```

### Trigonometric and exponential

```python
simplify_modulo(parse('cos(2*x)'), ['sin(x) == 1/3'])
```
```text
= 7/9
```

```python
simplify_modulo(parse('exp(2*x) + exp(-x)'), ['exp(x) == 2'])
```
```text
= 9/2
```

```python
simplify_modulo(parse('x^2 + y'), ['x^2 + y^2 == 1'], variables=[x])
```
```text
= x^2 + y
```

```python
simplify(parse('sin(x)^2'), modulo='cos(x) == 1/2')
```
```text
= 3/4
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `variables` |  | `None` | the variables (None: the free symbols) |
| `seconds` |  | `30.0` | ``seconds`` is a cooperative time budget (None for none); when it runs out the input is returned. |

## Returns

expression

## Related functions

[`simplify`](simplify.md) · [`groebner_basis`](groebner_basis.md) · [`polynomial_reduce`](polynomial_reduce.md)

## Guides

[Simplification modulo equations and zero recognition](guide-simplification-modulo-zero.md)
