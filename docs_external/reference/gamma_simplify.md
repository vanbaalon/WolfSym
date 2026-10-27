# gamma_simplify

> `gamma_simplify(expr, report=False, beta=False)`  
> reduce ratios and products of Gamma, factorial, binomial, pochhammer and beta.

*Module:* `wolfsymb.gammasimp`

## Details

- Factors are collected by argument class: `Gamma(S + c)` and `Gamma(S + c')` share a class when the non-constant parts agree and c - c' is an integer (or a combination of integer symbols). Inside a class every factor becomes a rational function times one reference Gamma, chosen to give the smallest result: `Gamma(x+3)/Gamma(x+1) = (x+1)(x+2)`, `n!/(n-2)! = n(n-1)`, `Gamma(x+n)/Gamma(x) = pochhammer(x, n)` for an integer symbol n known to be nonnegative.
- Across classes: reflection `Gamma(z)Gamma(1-z) = pi/sin(pi z)` (also `Gamma(1/2+x)Gamma(1/2-x) = pi/cos(pi x)`), duplication `Gamma(z)Gamma(z+1/2) = 2^(1-2z) sqrt(pi) Gamma(2z)` and, with `beta=True`, `Gamma(a)Gamma(b)/Gamma(a+b) = beta(a,b)` (off by default because `beta` has no numerical evaluator). `beta(a, b)`, `binomial` and `pochhammer` are expanded through Gamma when that cancels. In sums, `polygamma(m, x+n)` terms of one class go to the smallest shift.
- The identities hold wherever the input is defined. At a pole of an input factor the reduced rational function is the limit, so the point is removable; `report=True` lists the poles (`conditions`) and `simplify(..., report=True)` keeps the full pole conditions of the input in `required_conditions`.

## Examples

### Basic examples

```python
gamma_simplify(parse('Gamma(x+1)/Gamma(x)'))
```
```text
= x
```

```python
gamma_simplify(parse('Gamma(x+3)/Gamma(x+1)'))
```
```text
= (x + 1) * (x + 2)
```

```python
gamma_simplify(parse('factorial(m)/factorial(m-2)'))
```
```text
= m * (m - 1)
```

```python
gamma_simplify(gamma(x + n)/gamma(x))
```
```text
= pochhammer(x, n)
```

symbolic integer n, and sums that collapse:


```python
gamma_simplify(parse('binomial(2*n, n)/binomial(2*n - 2, n - 1)'))
```
```text
= (4 * n - 2) / n
```

```python
gamma_simplify(parse('pochhammer(1, n) - factorial(n)'))
```
```text
= 0
```

```python
gamma_simplify(parse('beta(a, b) - beta(b, a)'))
```
```text
= 0
```

facts= supplies the integrality and sign of a symbol that carries no flags:


```python
k = symbol('k')
gamma_simplify(gamma(x + k)/gamma(x))
```
```text
= Gamma(k + x) / Gamma(x)
```

```python
k = symbol('k')
gamma_simplify(gamma(x + k)/gamma(x), facts=Assumptions('element(k,integers) && k>=0'))
```
```text
= pochhammer(x, k)
```

```ws
gammaSimplify(Gamma(x + 1)/Gamma(x))
```
```text
x
```

### Reflection and duplication

```python
gamma_simplify(parse('Gamma(x)*Gamma(1 - x)'))
```
```text
= pi / sin(pi * x)
```

```python
gamma_simplify(parse('Gamma(x)*Gamma(x + 1/2)'))
```
```text
= 2^(1 - 2 * x) * sqrt(pi) * Gamma(2 * x)
```

```python
gamma_simplify(parse('Gamma(a)*Gamma(b)/Gamma(a + b)'), beta=True)
```
```text
= beta(a, b)
```

### Conditions

```python
gamma_simplify(parse('Gamma(x+1)/Gamma(x)'), report=True)
```
```text
= {'value': x, 'conditions': ['x + 1 not in {0, -1, -2, ...}', 'x not in {0, -1, -2, ...}'], 'removable': True}
```

```python
simplify(parse('Gamma(x+1)/Gamma(x)'), report=True)['required_conditions']
```
```text
= [0 != Gamma(x), not(eq(0, fractionalPart(re(x + 1))) && eq(0, im(x + 1)) && re(x + 1) <= 0), not(eq(0, fractionalPart(re(x))) && eq(0, im(x)) && re(x) <= 0)]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `report` | bool | `False` | ``report=True`` returns ``{"value", "conditions", "removable"}``: ``conditions`` are the argument values at which a Gamma factor of the input has a pole, and ``removable`` says that where the reduced form is finite it is the limit of the input there (the input itself is undefined at those points). >>> from wolfsymb import parse >>> gamma_simplify(parse("Gamma(x+1)/Gamma(x)")) x |
| `facts` |  | `None` |  |
| `beta` | bool | `False` | ``beta=True`` also folds ``Gamma(a)Gamma(b)/Gamma(a+b)`` into ``beta(a, b)`` (off by default: ``beta`` has no numerical evaluator, the Gamma form has). ``report=True`` returns ``{"value", "conditions", "removable"}``: ``conditions`` are the argument values at which a Gamma factor of the input has a pole, and ``removable`` says that where the reduced form is finite it is the limit of the input there (the input itself is undefined at those points). >>> from wolfsymb import parse >>> gamma_simplify(parse("Gamma(x+1)/Gamma(x)")) x |

## Returns

expression, or {'value', 'conditions', 'removable'} with report=True

## Algorithms and credits

- Gamma arguments are grouped by class modulo the integers (integer symbols included) and each class is reduced to
  one reference Gamma; sums are compared in this normal form. Term-ratio view of hypergeometric terms: P. Paule and
  M. Schorn, *A Mathematica version of Zeilberger's algorithm for proving binomial coefficient identities*,
  J. Symbolic Comput. 20 (1995); M. Petkovsek, H. Wilf, D. Zeilberger, *A = B* (1996). Design ideas of SymPy's
  `combsimp`/`gammasimp` (BSD); no code taken.

## Related functions

[`simplify`](simplify.md) · [`polygamma`](polygamma.md)

## Guides

[Radicals and Gamma ratios in simplify](guide-simplification-radicals-gamma.md)
