# QuotientRing.branch

> `R.branch(gen, var, point=oo, leading=L, order=6)`  
> the root of gen's defining polynomial whose expansion starts with L, as a series in the parameter var at point.

*Module:* `wolfsymb`

## Details

- The defining polynomial is a basis element in gen alone, else gen's minimal polynomial.
- `leading` is required: the leading behaviour of the wanted root, for example `u/g` for the physical branch of a Zhukovsky variable at u → ∞, or `g/u` for the other one.
- Quadratics use the explicit root that matches. Other degrees use Newton–Puiseux steps (fractional exponents are allowed), then Newton's iteration once the remaining root is simple.
- When several roots continue the given leading term (a multiple root that splits), the error asks for more leading terms, for example `leading=t + t**Fraction(3, 2)`.
- `var` must be a parameter, not a generator. `order` is the last exponent kept.

## Examples

### Basic examples

```python
Z = quotient_ring([x], [g*x**2 - u*x + g])
Z.branch(x, u, oo, leading=u/g, order=4)
```
```text
= u / g - g / u - g^3 / u^3 + O(1 / u^5)
```

```python
Z.branch(x, u, oo, leading=g/u, order=4)
```
```text
= g / u + g^3 / u^3 + O(1 / u^5)
```

```python
R.branch(xp, u, oo, leading=u/g, order=3)
```
```text
= u / g + 1/2 * I / g - g / u + 1/2 * I * g / u^2 + (g / 4 - g^3) / u^3 + O(1 / u^4)
```

### Scope

A cubic: three roots near t = 0


```python
K = quotient_ring([y], [y**3 - y - t])
K.branch(y, t, 0, leading=1, order=4)
```
```text
= 1 + t / 2 - 3 * t^2 / 8 + t^3 / 2 - 105 * t^4 / 128 + O(t^5)
```

```python
K.branch(y, t, 0, leading=-t, order=4)
```
```text
= -t - t^3 + O(t^5)
```

Puiseux exponents:


```python
P = quotient_ring([y], [y**3 - t*y - t**2])
P.branch(y, t, 0, leading=t**Fraction(1, 2), order=2)
```
```text
= sqrt(t) + t / 2 - 3 * t^(3/2) / 8 + t^2 / 2 + O(t^(5/2))
```

Small coupling instead of large u:


```python
Z.branch(x, g, 0, leading=u/g, order=3)
```
```text
= u / g - g / u - g^3 / u^3 + O(g^4)
```

### Options

```python
Z2 = quotient_ring([x], [g*x**2 - u*x + g])
Z2.branch(x, u, point=oo, leading=u/g, order=3)
```
```text
= u / g - g / u - g^3 / u^3 + O(1 / u^4)
```

### Possible issues

```python
# raises: (y - t)^2 = t^3 has two roots starting with t
quotient_ring([y], [(y - t)**2 - t**3]).branch(y, t, 0, leading=t, order=3)
```
```text
! UnsupportedDomainError: branch: several roots continue this leading term; give more leading terms to choose one
```

More leading terms select one:


```python
quotient_ring([y], [(y - t)**2 - t**3]).branch(y, t, 0, leading=t + t**Fraction(3, 2), order=3)
```
```text
= t + t^(3/2) + O(t^(7/2))
```

```python
# raises: t is not the start of a root of y^3 = t
quotient_ring([y], [y**3 - t]).branch(y, t, 0, leading=t, order=2)
```
```text
! UnsupportedDomainError: branch: the leading term is not the start of a root
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `point` |  | `'oo'` | The root of gen's defining polynomial selected by its leading behaviour, as a series in the parameter ``var`` at ``point``. |
| `leading` |  | `None` | Required leading behaviour of the chosen root as var approaches point (for example u/g), which selects one root of the generator's defining polynomial; None (default) raises ValueError. |
| `order` |  | `6` | the monomial order ("lex", "grevlex", ...) or the series order, as in the forms above |

## Algorithms and credits

- Newton–Puiseux method: I. Newton (letters to Oldenburg, 1676); V. Puiseux, *Recherches sur les
  fonctions algébriques*, J. Math. Pures Appl. 15 (1850) 365–480; see R. J. Walker, *Algebraic
  Curves*, Princeton (1950), ch. IV. Each correction comes from the lower convex hull (Newton polygon)
  of F(L + δ); once the remaining root is simple, Newton's iteration on truncated series finishes
  quadratically. Quadratic defining polynomials use the explicit root.
- Certified truncation: each generator is replaced by its truncation plus δ·tᴺ with a fresh symbol δ,
  and N is doubled until no requested coefficient depends on δ (ADR-005).
- Zhukovsky variables x(u) + 1/x(u) = u/g in the Quantum Spectral Curve: N. Gromov, *Introduction to
  the spectrum of N = 4 SYM and the quantum spectral curve* (2017),
  [arXiv:1708.03648](https://arxiv.org/abs/1708.03648).

## Related functions

[`QuotientRing.series`](QuotientRing.series.md) · [`QuotientRing.minimal_polynomial`](QuotientRing.minimal_polynomial.md) · [`series`](series.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)
