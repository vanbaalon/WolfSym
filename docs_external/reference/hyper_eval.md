# hyper_eval

> `hyper_eval(expr, z=None, digits=30, substitutions=None)`  
> a HyperResult: the value (a certified ball, or the exact number), its trust label, the plan.
>
> `hyper_eval(expr, digits=..., method=..., goal=..., allow=[...], path=..., certified=...)`  
> the same through an explicit representation plan (hyper_plan).

*Module:* `wolfsymb`

## Details

- Every head with numerical parameters is planned (hypergeom.hyper_plan): Arb directly (the default wherever Arb has a certified method), a special-case closed form, a 2F1 transformation edge, parameter shifts from an anchor (Euler-integral strip or a convergent anchor) with exact contiguity coefficients and a stable recurrence direction, the ODE germ (certified Taylor transport), asymptotic or convergent expansions (Kummer U with Olver's bound; q+1Fq at infinity), the combined resonant limit (2F1 near z = 1 or infinity with integer exponent differences), the value of q+1Fq at z = 1 by a connection matrix. q+1Fq outside |z| < 1, which the heads cannot do, is transported or expanded at infinity.
- Trust: `symbolically_certified` when the expression folds to an exact number, `numerically_enclosed` for a certified ball (`enclosure` is the exact ball), `heuristic` only with certified=False (warning W_HEURISTIC). Certified mode never returns an unenclosed value: no route raises NoCertifiedMethod; a genuine lower-parameter pole raises ParameterPole.
- A path (ContinuationPath or exact points ending at z) continues the principal germ along it: the result's `sheet` names the homotopy class. W_NEAR_SINGULAR flags a point or parameter close to a singular locus (the precision is raised). A route that fails at run time falls back to the next best one (plan.failures).
- Linear combinations of heads are evaluated head by head and combined in ball arithmetic (one Arb call when every head goes to Arb). `hypergeom.hyper_eval_batch` reuses cached plans (H-B17).

## Examples

### Basic examples

```python
res = hyper_eval(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(1, 5), x), z=3)
res.value, res.trust, res.method
```
```text
= (Ball(real='-0.73275796813053285948800209151307214', imag='-0.67516669032238510231906146221824008', radius=1.01e-35, certified=True), 'numerically_enclosed', 'arb_direct')
```

```python
print(hyper_eval(hypergeometric2F1(Fraction(1, 3), Fraction(4, 3), Fraction(1, 5), Fraction(1, 2))).plan.explain())
```
```text
plan for hypergeometric2F1(1/3, 4/3, 1/5, 1/2): 30 digits, goal=certified, method=auto
chosen: arb_direct - predicted cost 81 us, digits lost ~0.0, trust numerically_enclosed
  why: Arb covers this regime with a certified ball (plan decision 2: Arb first)
  1. [evaluate] hypergeometric2F1(1/3, 4/3, 1/5, 1/2): acb_hypgeom_2f1 with the exact-integer-difference flags AB; transformations and continuation chosen by Arb (cut z in (1, inf), continuous from below)
      identity: Arb (Johansson, ACM TOMS 45, 2019): series, transformations or asymptotics chosen inside Arb, every truncation bounded
      assumptions: numerical parameters; exact-integer-difference flags decided exactly
      branch: principal values (Mathematica's cuts)
alternatives:
  - special_case: pruned, cost 280 us (lower bound): hyper_simplify costs more than the best route (not tried)
  - transformation: pruned, cost 141 us (lower bound): the transformed series cost at least as much as the best route (Arb's own 2F1 already picks a transformation internally)
  - connection_value: not_applicable: only for q+1Fq exactly at z = 1
  - unit_argument: not_applicable: q+1Fq with p >= 3 near z = 1 (2F1: Arb and the transformation graph)
  - resonant_limit: not_applicable: z is not in the convergence region of the resonant expansion (|1 - z| < 0.8 at 1, |z| > 1.25 at infinity)
  - asymptotic: not_applicable: |z| = 0.5 < 2: the expansion at infinity converges too slowly here
  - transport: applicable, cost 463 us: costlier than arb_direct: certified ODE continuation (germ); score 463 vs 80.7
  - parameter_shifts: pruned, cost 1.1 ms (lower bound): two anchor values plus the reduction cost more than the best route; the target needs no shift for Arb
  - divergent_summation: not_applicable: only for divergent series (p > q + 1)
  - mpmath: rejected, cost 490 us: no enclosure (trust heuristic): needs certified=False
```

### Scope

```python
# 3F2 outside the unit disk: the heads have no certified method, the planner transports the ODE germ
r = hyper_eval(hyper([Fraction(11, 6), Fraction(-5, 2), Fraction(1, 2)], [3, Fraction(2, 5)], Fraction(-1, 3) + I))
r.value, r.method
```
```text
= (Ball(real='0.52981918501745673527506347520042597404653435277416374', imag='-2.5543507289081434314970892783708595003115934633809077', radius=5.06e-46, certified=True), 'transport')
```

```python
hyper_eval(hyper([Fraction(1, 3), Fraction(1, 2), Fraction(1, 4)], [Fraction(3, 2), Fraction(7, 4)], 1), digits=40).method
```
```text
= connection_value
```

```python
# HGE §5.3: outside the Euler strip, from an Euler anchor by exact contiguity relations
F = hypergeometric2F1(Fraction(1, 3), Fraction(-7, 3), Fraction(-1, 4), Fraction(1, 3))
hyper_eval(F, method='parameter_shifts', anchor='euler_integral', digits=80).agrees_with(hyper_eval(F, method='flint', digits=100), 78)
```
```text
= True
```

```python
# another sheet: one loop around z = 1
loop = [Fraction(1, 2), Fraction(1, 2) + I, 2 + I, Fraction(5, 2), 2 - I, Fraction(1, 2) - I, Fraction(1, 2)]
r = hyper_eval(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(3, 4), Fraction(1, 2)), path=loop)
r.value, r.sheet
```
```text
= (Ball(real='0.708176743133058186413051962927980218490139183128435370839720928911523', imag='1.69219763921201461287935664155336101007537722599332924929081027239549', radius=2.57e-62, certified=True), 'z = 1/2, g[1]^-1')
```

### Options

```python
hyper_eval(hyper([1, 1], [0], x, regularized=True), z=0, digits=80).equals_exact(0)
```
```text
= True
```

```python
# convention: 'principal' (default) or 'mathematica' (Appell heads whose sheet differs)
hyper_eval(appellF1(Fraction(1, 3), Fraction(1, 2), Fraction(2, 7), Fraction(5, 4), -2, Fraction(-3, 2)), digits=15, convention='principal').value
```
```text
= 0.79205923395561415479241071881010309542971
```

```python
hyper_eval(hyper([a, 1], [2], x), substitutions={a: 1, x: Fraction(1, 2)}, digits=20).value
```
```text
= 1.386294361119890618834464
```

```python
r = hyper_eval(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(3, 4), 3 + I), goal='symbolic_relation')
r.method, r.relation
```
```text
= ('transformation', Gamma(1/6) * Gamma(3/4) * hypergeometric2F1(1/3, 7/12, 5/6, 3/10 - 1/10 * I) / ((-3 - I)^(1/3) * Gamma(5/12) * Gamma(1/2)) + Gamma(-1/6) * Gamma(3/4) * hypergeometric2F1(1/2, 3/4, 7/6, 3/10 - 1/10 * I) / (sqrt(-3 - I) * Gamma(1/4) * Gamma(1/3)))
```

```python
r = hyper_eval(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(3, 4), Fraction(1, 2)), method='mpmath', certified=False)
r.trust, r.warnings
```
```text
= ('heuristic', ['W_HEURISTIC'])
```

```python
F = hypergeometric2F1(Fraction(1, 3), Fraction(-7, 3), Fraction(-1, 4), Fraction(1, 3))
r = hyper_eval(F, method='parameter_shifts', anchor=(0, 3, 2), digits=40, crosscheck=True)
r.crosscheck
```
```text
= {'certificate': True, 'euler_quadrature_agrees': True}
```

```python
hyper_eval(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(3, 4), 3 + I), allow=['transformation', 'transport']).method
```
```text
= transformation
```

```python
from wolfsymb.hypergeom import hyper_plan
p = hyper_plan(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(3, 4), 3 + I), digits=25)
hyper_eval(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(3, 4), 3 + I), plan=p).method
```
```text
= arb_direct
```

```python
[hyper_eval(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(3, 4), 3 + Fraction(k, 10)), cache=True).plan.cached for k in range(3)]
```
```text
= [False, True, True]
```

```python
hyper_eval(hyper([Fraction(1, 3), Fraction(1, 2)], [], Fraction(1, 2)), summation='mb', direction='below').method
```
```text
= divergent_summation
```

### Possible issues

```python
# raises: the ordinary function at a pole raises; the regularized one is finite
hyper_eval(hypergeometric2F1(1, 1, 0, x), z=Fraction(1, 2))
```
```text
! ParameterPole: hypergeometric2F1(1, 1, 0, 1/2): the lower parameter 0 is a pole of the ordinary function
  hint: use the regularized form (finite there) or hyper_laurent
```

```python
# raises: a divergent 2F0 has no value without a summation prescription (NoCertifiedMethod)
hyper_eval(hyper([Fraction(1, 3), Fraction(1, 2)], [], Fraction(1, 10)))
```
```text
! NoCertifiedMethod: no route for hypergeometricPFQ(2, 0, 1/3, 1/2, 1/10) delivers the requested evidence: arb_direct: 2F0 with p > q + 1 diverges (no value without a summation prescription, HG4); special_case: no special-case rule applies (hyper_simplify leaves a hypergeometric head); transformation: the transformation graph is for 2F1; connection_value: only for q+1Fq exactly at z = 1; unit_argument: q+1Fq with p >= 3 near z = 1 (2F1: Arb and the transformation graph); resonant_limit: resonant limits are implemented for the ordinary 2F1; asymptotic: expansions at infinity: q+1Fq and Kummer U; transport: divergent pFq (p > q + 1): the ODE has an irregular singularity at 0, no analytic germ; parameter_shifts: every anchor has the same argument z, where Arb has no certified method either (shifts do not move z); divergent_summation: a divergent series has no value without a stated summation: pass summation='mb' (Mellin-Barnes, certified for p = q + 2) or summation='borel' (heuristic) - HGE §12.7; mpmath: a divergent series has no value without a stated summation (HGE §12.7)
  hint: certified=False admits heuristic values; see hyper_plan(...).explain()
```

### Scripts

```ws
hyperEval(hyper({1/2, 1/2}, {1}, 1/3), 20)
```
```text
1.103845772797212254324838
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `z` | number \| None | `None` | the value of the heads' argument |
| `digits` | int | `30` | significant digits of the ball |
| `substitutions` | Mapping \| None | `None` | values of symbols, substituted first |
| `certified` | bool | `True` | False admits heuristic values (mpmath, uncertified expansions) |
| `path` | ContinuationPath \| list \| None | `None` | continue along this path: the value on its sheet |
| `method` | str | `'auto'` | force a route: arb_direct ('flint'), special_case, transformation, parameter_shifts, transport ('ode'), asymptotic, resonant_limit, connection_value, mpmath |
| `goal` | str | `'certified'` | certified, fast_float, continuation, symbolic_relation |
| `allow` | list \| None | `None` | restrict the routes |
| `anchor` | str \| tuple \| dict | `'auto'` | parameter shifts: 'euler_integral', 'convergent', or an explicit anchor shift |
| `plan` | Plan \| None | `None` | replay a recorded plan |
| `cache` | bool | `False` | reuse the method of a cached plan with the same signature |
| `crosscheck` | bool | `False` | independent checks (Euler quadrature of an anchor, the symbolic certificate, the resonant formula) |
| `summation` | str \| None | `None` | 'mb' or 'borel': the only door to a divergent pFq (p > q + 1) |
| `direction` | str \| float \| None | `None` | 'above'/'below' on the Stokes line (MB), the ray angle (Borel) |
| `convention` | str | `'principal'` | ``z`` sets the heads' argument; ``substitutions`` maps symbols to values first; ``method``, ``goal``, ``allow``, ``anchor``, ``cache``: see hyper_plan; ``plan`` replays a recorded Plan; ``crosscheck=True`` adds independent checks (Euler quadrature of a shift anchor, the symbolic certificate, the resonant formula). ``summation`` ("mb" or "borel") and ``direction``: the only way to a value of a divergent pFq (p > q + 1). Appell heads (appellF1..F4) and parameter-derivative nodes (hypergeometricPFQDerivative, derivative heads of 0F1/1F1/2F1) are planned by their own graphs (hyper_plan); ``convention="mathematica"`` selects Mathematica's AppellF3 where its rule is known (appell.plan_appell; default "principal"). ``certified=True`` (default) never returns an unenclosed value: NoCertifiedMethod is raised when no certified route exists; ``certified=False`` admits a heuristic value (trust "heuristic", warning W_HEURISTIC). Raises errors.ParameterPole at a pole of the ordinary function. |

## Returns

HyperResult(value, trust, plan, digits, sheet, path, warnings, enclosure, relation, method, crosscheck); plan.explain() lists the chosen route and why every alternative was not taken; equals_exact(v), agrees_with(other, digits), overlaps(other).

## Errors

- `E_PARAMETER_POLE`: a pole of the ordinary function
- `E_NO_CERTIFIED_METHOD`: no route delivers an enclosure (or every route failed)

## Algorithms and credits

- Values: F. Johansson, "Computing hypergeometric functions rigorously", ACM Trans. Math. Softw. 45 (2019),
  [arXiv:1606.06977](https://arxiv.org/abs/1606.06977); FLINT/Arb `acb_hypgeom_0f1`, `_1f1`, `_u`, `_2f1`
  (with the flags for exact integer parameter differences), `_pfq`.
- Conventions and identities: NIST DLMF chapters 13 (Kummer), 15 (Gauss), 16 (generalized), 10 (Bessel),
  [dlmf.nist.gov](https://dlmf.nist.gov); Mathematica's documentation of Hypergeometric2F1 etc.
- Oracle: Mathematica 15.0.1 (tests/fixtures/hypergeom/reference.json, 341 points, 50 digits).

- Planner (HG-07): representation graph and cost model after HGE-1 §10; Arb first where it applies (F. Johansson,
  ACM TOMS 45 (2019)); stable recurrence directions by Poincare-Perron analysis, Olver's algorithm
  (F. W. J. Olver, *Numerical solution of second-order linear difference equations*, J. Res. NBS 71B (1967)) and
  Miller's backward recurrence (W. Gautschi, *Computational aspects of three-term recurrence relations*, SIAM Rev. 9
  (1967)); certification by interval transfer matrices (exact coefficients, outward rounding).
- Transport and expansions: M. Mezzarobba, NumGfun (ISSAC 2010) design (cpp/holonomic); Olver's bound for Kummer U
  (DLMF 13.7.5); resonant limits as whole-combination Laurent expansions (DLMF 15.8.8, 15.8.10).

## Related functions

[`hyper`](hyper.md) · [`evaluate`](evaluate.md) · [`hyper_simplify`](hyper_simplify.md) · [`hypergeom.hyper_plan`](hypergeom.hyper_plan.md)

## Guides

[Hypergeometric functions](guide-hypergeometric.md)
