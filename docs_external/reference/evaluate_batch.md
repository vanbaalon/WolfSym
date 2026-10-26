# evaluate_batch

> `evaluate_batch(outputs, inputs, points, digits=30, time_limit=None)`  
> ball values of the outputs at each point (a row of values for the input symbols), with a status per point and output: a `BatchResult`.
>
> `evaluate_batch(outputs, inputs, points, digits=12, backend='fast')`  
> hypergeometric heads with numeric parameters by the FP64 fast path (digits <= 15): estimated, not certified, with Arb for the points whose estimate is too large.

*Module:* `wolfsymb`

## Details

- The semantics of `evaluate(..., backend="arb")`. At each point the outputs share one evaluation of their common subexpressions, and the precision is raised only for the outputs not yet accurate.
- Statuses (`BATCH_STATUS`): `finite`; `domainInvalid` (undefined or outside the domain: arg(0), a real-only function at a non-real value; `message(i, j)` says which); `nonfinite` (a pole or singular point: the ball stays infinite as the precision rises); `unsupported` (declared functions, derivative heads, symbols that are not inputs); `precisionExhausted`; `cancelled`. One pole does not discard the batch.
- `BatchResult`: numpy arrays `values` (complex midpoints, NaN unless finite or precisionExhausted), `radius`, `status`, `certified` (False where an η tail was only estimated), of shape (points, outputs); `ball(i, j)`, `status_name(i, j)`, `message(i, j)`, `counts()`.
- Point values: exact numbers or closed expressions (π/3); Python and numpy floats are taken as their exact binary values (0.1 is 3602879701896397/2^55).
- Cancellation is cooperative: `time_limit` (seconds) or `interrupt_all()` stop the batch between points and inside the evaluation of a point, and the entries not reached are `cancelled` (no exception). A single Arb call (one polylogarithm or η sum) is not interrupted.
- `backend='fast'` (opt-in, digits ≤ 15; wolfsymb.hypergeom.fast.fast_evaluate_batch): when every output is a hypergeometric head with numeric parameters, the FP64 polyalgorithm evaluates the points; fast points are `finite` with `certified=False` and the error estimate as radius, points whose estimate exceeds 10^-digits are recomputed by Arb (`certified=True`). Other outputs (or digits > 15) use the certified evaluator.

## Examples

### Basic examples

```python
res = evaluate_batch([1 / (x - y), arg(x + I*y)], [x, y], [[1, 1], [0, 0], [-1, 0], [Fraction(1, 2), 2]])
res
```
```text
= BatchResult(4 points x 2 outputs, {'finite': 5, 'domainInvalid': 1, 'nonfinite': 2})
```

```python
res.status.tolist()
```
```text
= [[2, 0], [2, 1], [0, 0], [0, 0]]
```

```python
res.message(1, 1)
```
```text
= evaluate: arg(0) is undefined
```

```python
str(res.ball(2, 1))
```
```text
= 3.14159265358979323846264338328
```

### Scope

```python
evaluate_batch([exp(x), floor(x)], [x], [[1 + 2j], [pi / 3]], digits=15).values
```
```text
= [[-1.13120438+2.47172667j         nan       +nanj]
 [ 2.84965391+0.j          1.        +0.j        ]]
```

```python
evaluate_batch([hpl(x, 0, 1) * exp(x)], [x], [[Fraction(k, 7)] for k in range(1, 5000)], time_limit=0.05).counts()['cancelled'] > 0
```
```text
= True
```

### Options

```python
r = evaluate_batch([hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(5, 4), x)], [x],
                   [[0.5], [2.5], [-3]], digits=12, backend='fast')
r.values.ravel(), r.certified.ravel()
```
```text
= (array([1.08837484+0.j        , 1.00947586-0.50343207j,
       0.80558898+0.j        ]), array([False, False, False]))
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` | int | `30` | ``backend="fast"`` (opt-in, ``digits`` <= 15): outputs that are hypergeometric heads with numeric parameters go through the FP64 fast path (wolfsymb.hypergeom.fast.fast_evaluate_batch): fast points are ``finite`` with ``certified=False`` and the error estimate as radius, points whose estimate is too large are recomputed by Arb (certified); any other output, or digits > 15, uses the certified evaluator as with ``backend="arb"``. |
| `time_limit` | float \| None | `None` | Cancellation is cooperative: ``time_limit`` (seconds) or ``interrupt_all()`` stop the batch between points and inside the evaluation of a point, and the entries not reached are ``cancelled`` (no exception). |
| `backend` | str | `'arb'` | The semantics are those of ``evaluate(..., backend="arb")``; at each point the outputs share one evaluation of their common subexpressions and the precision is raised only for those not yet accurate. Values are exact numbers or closed expressions (pi/3); Python and numpy floats are taken as their exact binary values. |

## Algorithms and credits

- Ball (midpoint–radius) arithmetic: FLINT/Arb, F. Johansson, *Arb: efficient arbitrary-precision
  midpoint-radius interval arithmetic*, IEEE Trans. Comput. 66 (2017),
  [arXiv:1611.02831](https://arxiv.org/abs/1611.02831). Elementary functions, Γ (`acb_gamma`), ζ (`acb_zeta`),
  ψ⁽ᵐ⁾ (`acb_polygamma`) and Stieltjes constants (`acb_dirichlet_stieltjes`) are Arb's.
- The precision starts at about 3.32 × digits + 36 bits and is doubled (up to 8 times) until the ball
  has the requested relative accuracy; a ball around 0 with radius below 2^−(3.32·digits + 4) counts as 0.

## Related functions

[`evaluate`](evaluate.md) · [`Ball`](Ball.md) · [`codegen.compile`](codegen.compile.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
