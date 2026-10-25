# QuotientRing.series

> `R.series(e, var, point=oo, order=6, branches={gen: leading, ...})`  
> the series of the ring element e in var with each listed generator replaced by its chosen branch.

*Module:* `wolfsymb`

## Details

- e is first put in normal form; each generator in `branches` is replaced by `R.branch(gen, var, point, leading=…)`.
- The precision is certified: each branch becomes its truncation plus δ·tᴺ with a fresh symbol δ, and N is increased until no requested coefficient depends on δ. Cancellations between branches therefore never give wrong coefficients; if they are too deep, the call raises instead.
- Returns a series object (see `series`).

## Examples

### Basic examples

```python
R.series(xp/xm, u, oo, order=3, branches={xp: u/g, xm: u/g})
```
```text
= 1 + I / u - 1 / (2 * u^2) + (2 * I * g^2 - 1/4 * I) / u^3 + O(1 / u^4)
```

```python
Z.series(x**2 + 1/x**2, u, oo, order=2, branches={x: u/g})
```
```text
= u^2 / g^2 - 2 + O(1 / u^3)
```

### Scope

The leading terms cancel; the coefficients shown are still exact:


```python
R.series(xp - xm, u, oo, order=3, branches={xp: u/g, xm: u/g})
```
```text
= I / g + I * g / u^2 + O(1 / u^4)
```

Mixed branches:


```python
R.series(xp*xm, u, oo, order=2, branches={xp: u/g, xm: g/u})
```
```text
= 1 + I / u - 1 / (2 * u^2) + O(1 / u^3)
```

### Options

```python
Z3 = quotient_ring([x], [g*x**2 - u*x + g])
Z3.series(x + 1/x, u, point=oo, order=3, branches={x: u/g})
```
```text
= u / g + O(1 / u^4)
```

### Properties and relations

x + 1/x = u/g holds on the branch to all orders:


```python
Z.series(x + 1/x, u, oo, order=4, branches={x: u/g})
```
```text
= u / g + O(1 / u^5)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `point` |  | `'oo'` | the expansion point |
| `order` |  | `6` | the monomial order ("lex", "grevlex", ...) or the series order, as in the forms above |
| `branches` | Mapping \| None | `None` | Mapping {generator: leading behaviour} that selects, for each generator, the root of its defining polynomial to expand along (None, default, means no generators are replaced). |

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

[`QuotientRing.branch`](QuotientRing.branch.md) · [`series`](series.md) · [`series_weighted`](series_weighted.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)
