# hypergeom.hyper_plan

> `hyper_plan(F, digits=30, method='auto', goal='certified', allow=None, certified=True, path=None, anchor='auto')`  
> the evaluation plan of one hypergeometric head: the chosen route, its nodes and the rejected alternatives.
>
> `hyper_plan(F, ..., summation=None, direction=None)`  
> a divergent pFq is planned only under an explicit summation

*Module:* `wolfsymb.hypergeom`

## Details

- Edges: arb_direct, special_case, transformation (2F1, DLMF 15.8), parameter_shifts (an anchor in the Euler-integral strip Re(c) > Re(b) > 0 - Re(a) > 0 for U - or a convergent/explicit anchor; exact rational contiguity coefficients along a lattice path avoiding the singular divisors; long shifts in one direction by the three-term recurrence with a Poincare-Perron stability analysis: forward, or Olver/Miller for a minimal solution), transport (certified ODE germ along the principal or the given path), asymptotic (U: DLMF 13.7.3 with Olver's bound; q+1Fq: the convergent expansion at infinity), resonant_limit, connection_value (q+1Fq at z = 1), mpmath (heuristic).
- Each candidate carries its identity, assumptions, branch action, predicted cost (a deterministic model in microseconds, calibrated against measurements) and digits lost, and the trust it delivers. Score = cost x trust penalty x (1 + digits lost / digits) x goal factor; candidates whose cheap lower bound exceeds the best score are not refined (status 'pruned'). Plan decision 2 (Arb first) is a consequence of the costs, not a special case.
- Certified propagation: anchors are Arb balls; exact reductions multiply them by exact rational coefficients; the three-term recurrence runs as an interval transfer-matrix product (integer fixed point for real data) at a precision raised by the predicted loss; the Olver value must lie in that enclosure. `direction` is one of forward, backward_miller, olver, boundary_value, fallback.
- The principal germ of Kummer U at large |z| is Arb's value: transport of the recessive solution is rejected with the predicted loss in explain(). Plans are deterministic functions of the input and the options; cache=True reuses the method of a plan with the same signature (region, integer-difference flags, options).
- Edges added by the integration: unit_argument (q+1Fq, p >= 3, with 0 < |1 - z| < 1/2: the Frobenius basis at 1 with certified connection constants, asymptotics.pfq_near_one - faster than transport there), divergent_summation (p > q + 1 only with summation='mb' (certified for p = q + 2) or 'borel' (heuristic)), parameter_derivative (hypergeometricPFQDerivative and derivative heads of 0F1/1F1/2F1 at |z| >= 1: path transport of the derivative's annihilator), and the Appell graph (special_case, appell_series, pfaffian_transport, mpmath) for appellF1..F4.

## Examples

### Basic examples

```python
print(hyper_plan(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(3, 4), 3 + I)).explain())
```
```text
plan for hypergeometric2F1(1/3, 1/2, 3/4, 3 + I): 30 digits, goal=certified, method=auto
chosen: arb_direct - predicted cost 126 us, digits lost ~0.0, trust numerically_enclosed
  why: Arb covers this regime with a certified ball (plan decision 2: Arb first)
  1. [evaluate] hypergeometric2F1(1/3, 1/2, 3/4, 3 + I): acb_hypgeom_2f1; transformations and continuation chosen by Arb (cut z in (1, inf), continuous from below)
      identity: Arb (Johansson, ACM TOMS 45, 2019): series, transformations or asymptotics chosen inside Arb, every truncation bounded
      assumptions: numerical parameters; exact-integer-difference flags decided exactly
      branch: principal values (Mathematica's cuts)
alternatives:
  - special_case: pruned, cost 280 us (lower bound): hyper_simplify costs more than the best route (not tried)
  - transformation: pruned, cost 140 us (lower bound): the transformed series cost at least as much as the best route (Arb's own 2F1 already picks a transformation internally)
  - connection_value: not_applicable: only for q+1Fq exactly at z = 1
  - unit_argument: not_applicable: q+1Fq with p >= 3 near z = 1 (2F1: Arb and the transformation graph)
  - resonant_limit: not_applicable: not resonant (c - a - b and a - b are not integers)
  - asymptotic: applicable, cost 39.2 ms: costlier than arb_direct: convergent expansion at infinity with certified constants and remainder; score 3.92e+04 vs 126
  - transport: applicable, cost 21.0 ms: costlier than arb_direct: certified ODE continuation (germ); score 2.1e+04 vs 126
  - parameter_shifts: pruned, cost 1.2 ms (lower bound): two anchor values plus the reduction cost more than the best route; the target needs no shift for Arb
  - divergent_summation: not_applicable: only for divergent series (p > q + 1)
  - mpmath: rejected, cost 490 us: no enclosure (trust heuristic): needs certified=False
```

```python
p = hyper_plan(hypergeometric2F1(Fraction(1, 3), Fraction(-7, 3), Fraction(-1, 4), Fraction(1, 3)),
               method='parameter_shifts', anchor='euler_integral', digits=80)
p.anchor, p.anchor_satisfies('Re(c) > Re(b) > 0'), p.avoids_parameter_poles, p.direction
```
```text
= (hypergeometric2F1(1/3, -7/3, 3/4, 1/3), True, True, 'forward')
```

### Scope

```python
# HGE §12.5: a minimal solution needs a backward method
p = hyper_plan(recurrent_hypergeom_case('minimal_solution'), method='parameter_shifts', digits=50)
p.direction, p.predicted_condition > 1e100, p.execute().value
```
```text
= ('olver', True, Ball(real='1.00013813977355355253228407652988754316241639879410133564099634926108060099008982', imag='0', radius=5.32e-74, certified=True))
```

```python
# U at large |z|: Arb, with the reason transport is rejected
p = hyper_plan(hypergeometricU(Fraction(1, 3), Fraction(1, 2), 200))
p.method, next(c for c in p.candidates if c.method == 'transport').reason.split(': ', 1)[1][:105]
```
```text
= ('arb_direct', 'U is the recessive solution as Re z -> +oo (U ~ z^(-a), the other Kummer solution ~ e^z z^(a-b)), so tran')
```

```python
# 3F2 at large |z|: the convergent expansion at infinity is cheaper than transport
hyper_plan(hyper([Fraction(11, 6), Fraction(-5, 2), Fraction(1, 2)], [3, Fraction(2, 5)], 50 + 50 * I)).method
```
```text
= asymptotic
```

```python
# where a recurrence beats Arb: a whole parameter ladder in one interval pass
L = parameter_ladder(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(3, 4), Fraction(1, 2)), (1, 0, 0), 200, digits=40)
L['method'], len(L['values'])
```
```text
= ('forward_interval', 201)
```

```python
# q+1Fq next to z = 1: the Frobenius basis at 1 (unit_argument)
hyper_plan(hyper([Fraction(1, 3), Fraction(1, 2), Fraction(1, 4)], [Fraction(3, 2), Fraction(7, 4)], Fraction(999, 1000))).method
```
```text
= unit_argument
```

```python
# a parameter derivative beyond the disk
hyper_plan(substitute(diff(hyper([a, Fraction(1, 2), Fraction(1, 4)], [Fraction(3, 2), Fraction(7, 4)], 2), a), {a: Fraction(1, 3)})).method
```
```text
= parameter_derivative
```

```python
# Appell heads: their own graph
hyper_plan(appellF4(Fraction(1, 3), Fraction(2, 5), Fraction(3, 4), Fraction(5, 6), -3, -2)).method
```
```text
= pfaffian_transport
```

### Options

```python
# Mathematica's AppellF3 rule outside the unit bidisk (x > 1, y > 0: four F2(1/x, 1/y) terms)
hyper_plan(appellF3(Fraction(1, 3), Fraction(1, 2), Fraction(1, 4), Fraction(1, 5), Fraction(5, 4), Fraction(7, 2), Fraction(1, 4)), convention='mathematica').method
```
```text
= special_case
```

```python
hyper_plan(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(17, 6), Fraction(99, 100)),
           allow=['transformation', 'resonant_limit', 'transport']).method
```
```text
= resonant_limit
```

```python
hyper_plan(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(3, 4), 3 + I), goal='symbolic_relation').method
```
```text
= transformation
```

```python
hyper_plan(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(3, 4), x), z=Fraction(1, 2), certified=False, method='mpmath').method
```
```text
= mpmath
```

```python
hyper_plan(hypergeometric2F1(a, Fraction(1, 2), Fraction(3, 4), x), substitutions={a: Fraction(1, 3), x: 2 + I}).method
```
```text
= arb_direct
```

```python
loop = [Fraction(1, 2), Fraction(1, 2) + I, 2 + I, Fraction(5, 2), 2 - I, Fraction(1, 2) - I, Fraction(1, 2)]
hyper_plan(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(3, 4), Fraction(1, 2)), path=loop).method
```
```text
= transport
```

```python
[hyper_plan(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(3, 4), 3 + Fraction(k, 10)), cache=True).cached for k in range(3)]
```
```text
= [True, True, True]
```

```python
rs = hyper_eval_batch([hypergeometric2F1(Fraction(1, 3) + Fraction(k, 100), Fraction(1, 2), Fraction(3, 4), 3) for k in range(20)])
sum(r.plan.cached for r in rs)
```
```text
= 20
```

```python
hyper_plan(hyper([Fraction(1, 3), Fraction(1, 2)], [], Fraction(1, 2)), summation='mb', direction='above').method
```
```text
= divergent_summation
```

### Possible issues

```python
# raises: a genuine pole is not planned around
hyper_plan(hypergeometric2F1(1, 1, 0, Fraction(1, 2)))
```
```text
! ParameterPole: hypergeometric2F1(1, 1, 0, 1/2): the lower parameter 0 is a pole of the ordinary function
  hint: use the regularized form (finite there) or hyper_laurent
```

### Scripts

```ws
hyperPlan(hypergeometricPFQ({1/3, 1/2, 1/4}, {3/2, 7/4}, 999/1000), 20)
```
```text
plan for hypergeometricPFQ(3, 2, 1/3, 1/2, 1/4, 3/2, 7/4, 999/1000): 20 digits, goal=certified, method=auto
chosen: unit_argument - predicted cost 11.0 ms, digits lost ~0.0, trust numerically_enclosed
  why: near the singular point z = 1 the local Frobenius expansion converges fast; transport from 0 needs many small steps there
  1. [connection] the column C of the series at 0 in the Frobenius basis at z = 1 (certified connection matrix 0 -> 1, cached per parameter set)
      identity: F = sum_j C_j y_j(1 - z) near 1 (exponents 0, 1, ..., q - 1 and s = sum b - sum a; logarithms when s is an integer)
      assumptions: s = 13/6
  2. [transport] the Frobenius elements at 1 transported 1 -> z (|1 - z| = 0.001 < 1/2)
      identity: asymptotics.pfq_near_one (Buhring/Norlund structure, certified by cpp/holonomic)
      branch: principal: cut z in (1, oo), continuous from below
alternatives:
  - arb_direct: applicable, cost 74.8 ms: costlier than unit_argument: Arb covers this regime with a certified ball (plan decision 2: Arb first); score 7.48e+04 vs 1.1e+04
  - special_case: not_applicable: no special-case rule applies (hyper_simplify leaves a hypergeometric head)
  - transformation: not_applicable: the transformation graph is for 2F1
  - connection_value: not_applicable: only for q+1Fq exactly at z = 1
  - resonant_limit: not_applicable: resonant limits are implemented for the ordinary 2F1
  - asymptotic: not_applicable: |z| = 0.999 < 2: the expansion at infinity converges too slowly here
  - transport: applicable, cost 42.8 ms: costlier than unit_argument: certified ODE continuation (germ); score 4.28e+04 vs 1.1e+04
  - parameter_shifts: pruned, cost 150.5 ms (lower bound): two anchor values plus the reduction cost more than the best route; the target needs no shift for Arb
  - divergent_summation: not_applicable: only for divergent series (p > q + 1)
  - mpmath: rejected, cost 460 us: no enclosure (trust heuristic): needs certified=False
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `z` |  | `None` |  |
| `digits` | int | `30` | target digits |
| `method` | str | `'auto'` | force one edge (aliases: flint/arb, ode, contiguous, limit, ...) |
| `goal` | str | `'certified'` | certified \| fast_float \| continuation \| symbolic_relation |
| `allow` | list \| None | `None` | restrict the edges |
| `certified` | bool | `True` | False admits heuristic edges |
| `path` | ContinuationPath \| None | `None` | the sheet (transport only) |
| `anchor` | str \| tuple \| dict \| RecurrenceCase | `'auto'` | parameter-shift anchor: 'euler_integral', 'convergent', a shift vector/dict |
| `substitutions` |  | `None` | a mapping symbol -> value applied first |
| `cache` | bool | `False` | reuse cached plans |
| `summation` | str \| None | `None` | 'mb' or 'borel' (divergent pFq) |
| `direction` | str \| float \| None | `None` | the side of the Stokes line (MB) or the Borel ray |
| `convention` | str | `'principal'` | ``method``: "auto" or one of METHODS (aliases: "flint"/"arb" -> arb_direct, "ode" -> transport, "contiguous" -> parameter_shifts, ...); ``goal``: "certified", "fast_float", "continuation", "symbolic_relation"; ``allow``: restrict to these methods; ``certified=False`` admits heuristic routes (mpmath, uncertified asymptotics); ``path``: a ContinuationPath (or list of exact points) ending at z - the value on that sheet (transport); ``anchor`` for parameter shifts: "auto", "euler_integral", "convergent", an explicit shift vector/dict, or a RecurrenceCase (``F`` may also be one); ``cache=True`` reuses the method of a cached plan with the same signature; ``convention`` ("principal" or "mathematica", Appell heads only: see appell.plan_appell). Raises ParameterPole at a genuine pole; a plan without a route has status "no_certified_method" (Plan.execute raises NoCertifiedMethod). |

## Returns

Plan: method, nodes, edges, estimated_cost (us), predicted_condition, trust, status, anchor, anchor_shift, direction, avoids_parameter_poles, no_unhandled_singular_step, anchor_satisfies(cond), explain(), execute(digits), replay(), to_dict(), candidates (with status and reason).

## Errors

- `E_PARAMETER_POLE`: a genuine lower-parameter pole of the ordinary function

## Algorithms and credits

- Planner (HG-07): representation graph and cost model after HGE-1 §10; Arb first where it applies (F. Johansson,
  ACM TOMS 45 (2019)); stable recurrence directions by Poincare-Perron analysis, Olver's algorithm
  (F. W. J. Olver, *Numerical solution of second-order linear difference equations*, J. Res. NBS 71B (1967)) and
  Miller's backward recurrence (W. Gautschi, *Computational aspects of three-term recurrence relations*, SIAM Rev. 9
  (1967)); certification by interval transfer matrices (exact coefficients, outward rounding).
- Transport and expansions: M. Mezzarobba, NumGfun (ISSAC 2010) design (cpp/holonomic); Olver's bound for Kummer U
  (DLMF 13.7.5); resonant limits as whole-combination Laurent expansions (DLMF 15.8.8, 15.8.10).

## Related functions

[`hyper_eval`](hyper_eval.md) · [`hypergeom.hyper_shift_reduce`](hypergeom.hyper_shift_reduce.md) · [`hypergeom.propagate_recurrence`](hypergeom.propagate_recurrence.md) · [`hypergeom.hyper_germ`](hypergeom.hyper_germ.md) · [`hypergeom.hyper_asymptotic`](hypergeom.hyper_asymptotic.md) · [`hypergeom.hyper_parameter_limit`](hypergeom.hyper_parameter_limit.md)

## Guides

[Hypergeometric functions](guide-hypergeometric.md)
