# limit_multivariate

> `limit_multivariate(f, [(x, a), (y, b), ...])`  
> the limit of f as the variables tend to the point (finite values, `oo`, `-oo`).
>
> `limit_multivariate(f, point, report=True)`  
> also returns the method and the witness paths.

*Module:* `wolfsymb`

## Details

- Returns the value, `oo`/`-oo`, `Indeterminate` when two paths with different limits exist (the report lists them), or `Unknown`. Paths: lines, parabolas, cubics and the curves of the Newton polygon of the denominator (with perturbations), and the two iterated limits. Proofs: weighted homogeneous lower bounds from the Newton polygon of the denominator when its edge form is definite (exact real root isolation), polar coordinates with bounded trigonometric coefficients, and continuity.
- The procedure is sound but not complete; quotients with `abs` or non-analytic denominators may stay `Unknown`. Mathematica: `Limit[f, {x, y} -> {a, b}]`.

## Examples

### Basic examples

```python
limit_multivariate(x*y/(x**2 + y**2), [(x, 0), (y, 0)])
```
```text
= Indeterminate
```

```python
limit_multivariate(x**2*y/(x**2 + y**2), [(x, 0), (y, 0)])
```
```text
= 0
```

### Scope

```python
limit_multivariate(x**3*y/(x**4 + y**2), [(x, 0), (y, 0)])
```
```text
= 0
```

```python
limit_multivariate(x**2*y/(x**4 + y**2), [(x, 0), (y, 0)], report=True)
```
```text
= (Indeterminate, {'method': 'paths', 'witnesses': [{'path': 'y = 0*x', 'limit': 0}, {'path': 'y = 1*x^2', 'limit': 1/2}, {'path': 'y = -1*x^2', 'limit': -1/2}, {'path': 'y = 2*x^2', 'limit': 2/5}], 'refutation': [{'path': 'y = 0*x', 'limit': 0}, {'path': 'y = 1*x^2', 'limit': 1/2}]})
```

```python
limit_multivariate(1/(x**2 + y**2), [(x, 0), (y, 0)])
```
```text
= oo
```

```python
limit_multivariate((x**2 + y**2)/(x + y)**2, [(x, oo), (y, oo)])
```
```text
= Indeterminate
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `report` |  | `False` | Returns the value, ``oo``/``-oo``, ``Indeterminate`` when two paths with different limits are found, or ``Unknown`` when neither a proof nor a refutation was found. With ``report=True`` returns ``(value, info)`` where ``info`` has the keys ``method``, ``witnesses`` (a list of {"path", "limit"}) and, for an Indeterminate result, ``refutation`` (the two disagreeing paths). |

## Algorithms and credits

- J. Cadavid, S. Molina, J. Vélez, *Limits of quotients of bivariate real analytic functions*, J. Symbolic Comput. 50 (2013): Newton polygon /
  weighted blow-up viewpoint, used for the weighted lower bounds.
- P. Alvandi, M. Kazemi, M. Moreno Maza, *Computing limits of real multivariate rational functions*, ISSAC 2016: the problem posed as
  critical-point analysis on spheres; here path families plus exact definiteness tests replace the regular-chain computations (sound, not complete).

## Related functions

[`limit`](limit.md) · [`directional_limit`](directional_limit.md) · [`asymptotic`](asymptotic.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
