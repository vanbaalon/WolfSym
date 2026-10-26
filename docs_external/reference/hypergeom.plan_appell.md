# hypergeom.plan_appell

> `hypergeom.plan_appell(e, digits=30, method='auto', goal='certified', allow=None, certified=True, path=None, convention='principal')`  
> the plan of an Appell head with numerical arguments: special_case, appell_series, pfaffian_transport or mpmath (what hyper_plan does for appellF1..F4).
>
> `hypergeom.describe_appell(e)`  
> (kind, parameters, x, y) of an Appell call, or None.
>
> `hypergeom.appell_series(e)`  
> (HornSeries with the head's parameters, the point (x, y) as exact Gaussian rationals or None).

*Module:* `wolfsymb.hypergeom`

## Details

- Candidates: `special_case` (an exact reduction to 2F1, hypergeom.appell.RULES), `appell_series` (the double series in C++ with a certified tail bound, near the origin), `pfaffian_transport` (the series at a scaled point, then certified Pfaffian transport along the radial path or the given path), `mpmath` (heuristic, certified=False only).
- `convention`: 'principal' (default: the radial continuation, limit from below on the cuts) or 'mathematica' (Mathematica's AppellF3 sheet where its rule is known: the principal value for |x| < 1, the four-term F3 -> F2 formula for real x > 1, y > 0; NoCertifiedMethod elsewhere).
- `APPELL_HEADS` maps each head name to (kind, number of parameters, Horn constructor name).

## Examples

### Basic examples

```python
A = appellF1(R(1, 3), R(1, 2), R(2, 7), R(5, 4), -2, R(-3, 2))
describe_appell(A)
```
```text
= (1, [1/3, 1/2, 2/7, 5/4], -2, -3/2)
```

```python
p = plan_appell(A, digits=15)
p.method, [(c.method, c.status) for c in p.candidates]
```
```text
= ('pfaffian_transport', [('special_case', 'not_applicable'), ('appell_series', 'not_applicable'), ('pfaffian_transport', 'chosen'), ('mpmath', 'rejected')])
```

```python
H, point = appell_series(A)
point, H.rank
```
```text
= ((-2, -3/2), 3)
```

### Options

```python
plan_appell(A, digits=15, method='auto', goal='certified', allow=None, certified=True, path=None, convention='principal').method
```
```text
= pfaffian_transport
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` | int | `30` | target digits |
| `method` | str | `'auto'` | force one candidate |
| `goal` | str | `'certified'` | as in hyper_plan |
| `allow` |  | `None` | restrict the candidates |
| `certified` | bool | `True` | False admits the heuristic mpmath route |
| `path` |  | `None` | an exact polygon (points (x, y)) from near the origin: the value on that sheet |
| `convention` | str | `'principal'` | 'principal' (default): the radial continuation of the series (the Mittag-Leffler star), cuts approached from below; 'mathematica': Mathematica's AppellF3 sheet where its rule is known (\|x\| < 1, or real x > 1, y > 0 through the four-term F3 -> F2 formula), NoCertifiedMethod elsewhere. Only Appell heads take 'mathematica'; univariate heads raise ValueError for it (they already follow Mathematica's branches). |

## Related functions

[`appellF1`](appellF1.md) · [`hypergeom.hyper_plan`](hypergeom.hyper_plan.md) · [`hypergeom.multi_eval`](hypergeom.multi_eval.md)

## Guides

[Hypergeometric functions](guide-hypergeometric.md)
