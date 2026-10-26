# hypergeom.fast.hyper_fast

> `hyper_fast(kind, params, z, tol=1e-12, fallback='arb')`  
> values of a hypergeometric function at many complex double points, each with an error estimate and a status (fast, arb, inexact, nonfinite, unsupported) and the route taken.

*Module:* `wolfsymb.hypergeom.fast`

## Details

- `kind`: "2f1" (a, b, c), "1f1" (a, b), "u" (a, b), "0f1" (b), "pfq" (upper then lower, with `p`, `q`). Parameters may be arrays broadcast against z (nearby parameters per point).
- Returns a `FastResult`: `values`, `error` (absolute estimate; for Arb points the radius plus the rounding of the midpoint), `status`, `method`, `ok`, `certified`, `counts()`, `method_counts()`, `masked()` (NaN where not ok), `seconds`, `throughput`.
- Branches as the heads: 2F1/q+1Fq cut (1, ∞) continuous from below, U cut (−∞, 0] continuous from above; doubles are their exact binary values. Lower-parameter poles are `nonfinite` (as `evaluate_batch`), divergent p > q + 1 `unsupported`.
- q+1Fq beyond the unit disk (Arb has no method): the expansion at infinity or ODE transport in double precision; points still above `tol` are recomputed by the certified planner when there are at most `certified_limit` (default 64) of them (status arb, method planner), else flagged inexact.

## Examples

### Basic examples

```python
r = hyper_fast('2f1', (1/3, 1/2, 5/4), np.array([0.5, 2.0, 0.5 + 0.866j, 1e4 + 3j]))
r.values
```
```text
= [1.08837484+0.j         1.09309123-0.47781127j 1.00832578+0.14147545j
 0.06259368+0.08969522j]
```

```python
r.counts(), list(r.method_names())
```
```text
= ({'fast': 4, 'arb': 0, 'inexact': 0, 'nonfinite': 0, 'unsupported': 0}, ['direct', 'inv_z', 'ode', 'inv_z'])
```

```python
# -log(1 - z)/z, continuous from below on the cut
x = np.array([1.5, 2.0, 7.0])
np.max(np.abs(hyper_fast('2f1', (1, 1, 2), x).values + np.log(1 - (x - 1e-300j)) / x))
```
```text
= 3.3311316346823484e-15
```

### Scope

```python
hyper_fast('u', (1/3, 1/2), np.array([-2.0, 30.0, 0.5 + 4j])).values
```
```text
= [0.57201912-0.75035145j 0.31896321+0.j         0.56128088-0.25256935j]
```

```python
hyper_fast('pfq', (1/2, 1/4, 1/3, 3/2, 7/4), np.array([0.5, 2.0]), p=3, q=2).counts()
```
```text
= {'fast': 2, 'arb': 0, 'inexact': 0, 'nonfinite': 0, 'unsupported': 0}
```

```python
# parameters per point (nearby parameters)
hyper_fast('2f1', (1/3 + np.linspace(0, 1e-3, 4), 1/2, 5/4), 0.7j).values
```
```text
= [0.97554816+0.08350595j 0.97551856+0.08358594j 0.97548895+0.08366592j
 0.97545933+0.08374589j]
```

### Options

```python
r = hyper_fast('2f1', (1, 2, 3), np.array([0.25, 0.9j]), regularized=True, tol=1e-10,
               fallback='flag', threads=1, max_prec=512)
r.values, r.counts()
```
```text
= (array([0.60291316+0.j        , 0.36625114+0.20640111j]), {'fast': 2, 'arb': 0, 'inexact': 0, 'nonfinite': 0, 'unsupported': 0})
```

```python
hyper_fast('pfq', (1/2, 3/2, 9/4), 0.3, p=1, q=2).values
```
```text
= (1.0456961305237293+0j)
```

```python
# q+1Fq beyond the disk: flagged points recomputed by the certified planner (at most 4 here)
r = hyper_fast('pfq', (1, 1, 1, 2, 2), np.array([1.0, 2.0, 191.5 + 13j]), p=3, q=2,
               certified_limit=4)
list(r.method_names()), r.values[0]          # 3F2(1, 1, 1; 2, 2; 1) = zeta(2)
```
```text
= (['planner', 'ode', 'planner'], np.complex128(1.6449340668482264+0j))
```

```python
# method= forces a 2F1 route (testing): the ODE transport at a point near e^(i pi/3)
hyper_fast('2f1', (1/3, 1/2, 5/4), 0.5 + 0.86j, method='ode').values
```
```text
= (1.0089983234909135+0.14097255826752608j)
```

### Possible issues

```python
# a pole of the ordinary function, Gauss's divergent sum at z = 1
[FAST_STATUS[s] for s in hyper_fast('2f1', (1, 1, 1.5), np.array([1.0])).status]
```
```text
= ['nonfinite']
```

```python
# without the Arb fallback, doubtful points stay flagged (masked() gives NaN)
hyper_fast('2f1', (0.25, 0.5, 2.0), np.array([1.0, 0.5]), fallback='flag').masked()
```
```text
= [       nan+nanj 1.03776307 +0.j]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `regularized` | bool | `False` | ``regularized``: the regularized form (not for U). ``tol``: relative tolerance of the error estimate; ``fallback``: "arb" (recompute failing points by Arb), "flag" (only mark them inexact) or "reference" (Arb for every point: reference values). |
| `tol` | float | `1e-12` | ``regularized``: the regularized form (not for U). ``tol``: relative tolerance of the error estimate; ``fallback``: "arb" (recompute failing points by Arb), "flag" (only mark them inexact) or "reference" (Arb for every point: reference values). |
| `fallback` | str | `'arb'` | ``regularized``: the regularized form (not for U). ``tol``: relative tolerance of the error estimate; ``fallback``: "arb" (recompute failing points by Arb), "flag" (only mark them inexact) or "reference" (Arb for every point: reference values). |
| `threads` |  | `None` | ``threads``: worker threads (None: automatic for large batches). |
| `p` | int \| None | `None` | ``kind``: "2f1" (params a, b, c), "1f1" (a, b), "u" (a, b), "0f1" (b) or "pfq" (upper then lower, with ``p``, ``q``). |
| `q` | int \| None | `None` | ``kind``: "2f1" (params a, b, c), "1f1" (a, b), "u" (a, b), "0f1" (b) or "pfq" (upper then lower, with ``p``, ``q``). |
| `max_prec` | int | `2048` |  |
| `method` | str \| None | `None` | ``method``: force a 2F1 route (one of FAST_METHODS; testing). ``certified_limit``: q+1Fq points outside the disk (and z = 1) that the fast routes do not resolve to ``tol`` are recomputed by the certified planner when there are at most this many (status ``arb``, method ``planner``; with ``fallback="arb"`` only), else they stay ``inexact``. |
| `certified_limit` | int | `64` | ``method``: force a 2F1 route (one of FAST_METHODS; testing). ``certified_limit``: q+1Fq points outside the disk (and z = 1) that the fast routes do not resolve to ``tol`` are recomputed by the certified planner when there are at most this many (status ``arb``, method ``planner``; with ``fallback="arb"`` only), else they stay ``inexact``. |

## Algorithms and credits

- 2F1: the power series (|z| ≤ 0.75 or cheapest), Pfaff z/(z−1) in both forms (the one with the smaller numerator
  parameters), the connection formulas 1−z (DLMF 15.8.4), 1−1/z (A&S 15.3.9), 1/z (DLMF 15.8.2), 1/(1−z)
  (DLMF 15.8.3) with Gamma coefficients (computed once by Arb when the parameters are shared by the batch, else a
  Lanczos approximation with a conditioning estimate), ranked by the predicted number of terms (López and Temme's
  region choice, J. L. López, N. M. Temme, *New series expansions of the Gauss hypergeometric function*, Adv.
  Comput. Math. 39 (2013)); connection formulas within 0.02 of a degenerate integer difference are skipped.
- Near e^(±iπ/3) and in degenerate cases: Taylor transport of the Gauss ODE from 0.45 z/|z| with steps of half the
  distance to the singular points, passing z = 1 on the side of Im z (the principal branch); this plays the role of
  the conformal-mapping method of Jacobs, Piret and Fornberg for the region no transformation covers
  (D. Jacobs, P. Piret, B. Fornberg, *Fast and accurate computation of the Gauss hypergeometric function*, 2022 —
  not implemented as such).
- q+1Fq beyond |z| = 0.75 (Arb has no method there): the convergent expansion at infinity (DLMF 16.8.8, |z| ≥ 1.8,
  upper parameters not differing by integers, Gamma coefficients by Arb once per batch), else Taylor transport of the
  order-(q+1) generalized hypergeometric equation from 0.45 z/|z| (steps of half the distance to 0 and 1, z = 1
  passed on the side of Im z), the local errors carried to z by the backward product of the transfer matrices; points
  still above ``tol`` go to the certified planner (hyper_eval) when at most ``certified_limit`` of them, else are
  flagged. H-B01-PFQ (120 points vs the planner at 20 digits): max error 5.9e-15, 96 % fast.
- 1F1: series, Kummer's transformation for Re z < 0, DLMF 13.7.2 for large |z|; U: DLMF 13.7.3 (exact when it
  terminates), DLMF 13.2.42 for small |z|; 0F1: series, the Hankel expansion DLMF 10.40.5 of I_(b−1)(2√z).
- Error estimate per point: eps Σ (2 + w_k)|t_k| plus a geometric tail for series; coefficient, power and
  cancellation errors for connection formulas; the error vector of the jet propagated through |T| for the ODE;
  first omitted term × 16–100 for the divergent expansions (×100 on the Stokes line of 1F1). Points above
  ``tol`` go to Arb (acb_hypgeom_2f1 with the exact integer-difference flags, acb_hypgeom_m/u/0f1/pfq) at 64,
  128, … bits.
- Validation (tests/unit/test_hypergeom_fast.py, tests/benchmarks/hypergeom_bench.py): on the H-B01 corpus the
  actual error never exceeds 1.5 × the estimate where it is above 1e-14, and every returned ok value agrees with
  Arb to 1e-12.

## Related functions

[`hypergeom.fast.fast_evaluate_batch`](hypergeom.fast.fast_evaluate_batch.md) · [`viz.hyper_complex_plot`](viz.hyper_complex_plot.md)

## Guides

[Hypergeometric functions: fast batches, plots and visual analysis](guide-hypergeometric-visual.md)
