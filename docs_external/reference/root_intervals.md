# root_intervals

> `root_intervals(p, x)`  
> the real roots of p as disjoint rational isolating intervals with multiplicities, increasing.
>
> `root_intervals(p, x, width=w)`  
> with every interval of width at most w.

*Module:* `wolfsymb`

## Details

- Mathematica: `RootIntervals[p]`. Other agents' contract: this is the isolator for sign charts, `Reduce` and CAD.
- p has rational coefficients and no symbol other than x. The result is a list of `RootInterval(lo, hi, multiplicity)` named tuples (exact `Fraction` endpoints) for the distinct real roots, in increasing order. Multiple roots are found through the square-free factorisation of p, and `multiplicity` is the multiplicity in p.
- Guarantees: `hi_i < lo_(i+1)`; an exactly known rational root is a point (`lo == hi`); otherwise the interval contains exactly one root of p, its endpoints are not roots, and the square-free factor of p vanishing there changes sign across it: a sign chart is read off from the signs at the endpoints (and the parity of the multiplicities). A constant has no real roots (`[]`); the zero polynomial is an error.
- Without `width` the intervals are widened to the simplest rationals in the gaps between neighbouring roots (x² − 2 gives [−2, −1] and [1, 2]); with `width` every non-point interval is bisected until hi − lo ≤ width.
- In scripts `rootIntervals(p, x)` returns `{{lo, hi}, multiplicity}` pairs; `width -> w` is the option.

## Examples

### Basic examples

```python
root_intervals(x**2 - 2, x)
```
```text
= [RootInterval(lo=Fraction(-2, 1), hi=Fraction(-1, 2), multiplicity=1), RootInterval(lo=Fraction(1, 2), hi=Fraction(2, 1), multiplicity=1)]
```

```python
root_intervals((x - 1)*(x + 2)**2, x)
```
```text
= [RootInterval(lo=Fraction(-2, 1), hi=Fraction(-2, 1), multiplicity=2), RootInterval(lo=Fraction(1, 1), hi=Fraction(1, 1), multiplicity=1)]
```

### Scope

Roots of different factors, a double root and a rational root:


```python
root_intervals(expand((x**2 - 2)*(x**3 - x - 1)*(x - Fraction(1, 3))**2), x)
```
```text
= [RootInterval(lo=Fraction(-2, 1), hi=Fraction(-1, 2), multiplicity=1), RootInterval(lo=Fraction(1, 3), hi=Fraction(1, 3), multiplicity=2), RootInterval(lo=Fraction(1, 1), hi=Fraction(15, 11), multiplicity=1), RootInterval(lo=Fraction(7, 5), hi=Fraction(2, 1), multiplicity=1)]
```

No real roots:


```python
root_intervals(x**4 + 1, x)
```
```text
= []
```

### Options

```python
root_intervals(x**2 - 2, x, width=Fraction(1, 1000))
```
```text
= [RootInterval(lo=Fraction(-5795, 4096), hi=Fraction(-181, 128), multiplicity=1), RootInterval(lo=Fraction(181, 128), hi=Fraction(5795, 4096), multiplicity=1)]
```

### Applications

The sign of p on each cell of the chart:


```python
p = expand((x + 1)*(x - 2)**2*(x**2 - 5))
r = root_intervals(p, x)
[(i.interval, i.multiplicity) for i in r]
```
```text
= [((Fraction(-3, 1), Fraction(-5, 3)), 1), ((Fraction(-1, 1), Fraction(-1, 1)), 1), ((Fraction(2, 1), Fraction(2, 1)), 2), ((Fraction(19, 9), Fraction(3, 1)), 1)]
```

### Properties and relations

Exactly one sign change across a non-degenerate interval:


```python
r = root_intervals(x**3 - 2, x)[0]
(substitute(x**3 - 2, {x: number(r.lo)}), substitute(x**3 - 2, {x: number(r.hi)}))
```
```text
= (-15/8, 6)
```

### Possible issues

```python
# raises: the zero polynomial
root_intervals(0*x, x)
```
```text
! ValueError: root_intervals: the zero polynomial has every number as a root
```

```python
# raises: only x may occur
root_intervals(a*x - 1, x)
```
```text
! UnsupportedDomainError: root_intervals: p must be a polynomial in x with rational coefficients, not in a
```

### Scripts

```ws
rootIntervals(x^2 - 2, x)
rootIntervals(x^2 - 2, x, width -> 1/100)
```
```text
{{{-2, -1/2}, 1}, {{1/2, 2}, 1}}
{{{-727/512, -181/128}, 1}, {{181/128, 727/512}, 1}}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `width` | Fraction \| int \| Expr \| None | `None` | maximal width of every non-degenerate interval |

## Returns

list of RootInterval(lo, hi, multiplicity), lo and hi exact Fractions

## Errors

- `E_DOMAIN`: another symbol than x, or non-rational coefficients
- `E_VALUE`: the zero polynomial or a non-positive width

## Algorithms and credits

- Square-free factorisation by FLINT (`fmpq_mpoly_factor_squarefree`); the real roots of each factor from FLINT/Arb's `arb_fmpz_poly_complex_roots` (certified isolating balls; F. Johansson, *Arb: efficient arbitrary-precision midpoint-radius interval arithmetic*, IEEE Trans. Computers 66 (2017), [doi:10.1109/TC.2017.2690633](https://doi.org/10.1109/TC.2017.2690633)), converted to exact rational endpoints; signs are re-verified in exact integer arithmetic, rational roots detected through the denominator bound of the leading coefficient, and overlapping intervals of different factors bisected. Cf. A. Akritas, *Elements of Computer Algebra with Applications* (Wiley, 1989) for the Vincent-Collins-Akritas alternative.

## Related functions

[`factor_square_free`](factor_square_free.md) · [`solve`](solve.md) · [`discriminant`](discriminant.md) · [`polynomial_gcd`](polynomial_gcd.md)

## Guides

[Polynomial toolkit: division, gcd, subresultants, square-free parts, decomposition, root isolation](guide-polytools.md)
