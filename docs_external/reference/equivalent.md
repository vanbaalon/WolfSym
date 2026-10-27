# equivalent

> `equivalent(a, b)`  
> `True` if a = b is proved, `False` if refuted with a witness, `Unknown` otherwise.
>
> `equivalent(a, b, evidence=True)`  
> a dict with `value`, `trust`, `witness` and `method`.

*Module:* `wolfsymb`

## Details

- The ladder: (1) L0 equality; (2) the canonical rational form of a − b over Q(i), when a − b is rational in its symbols; (3) the canonical rational form with non-rational atoms (calls, radicals, symbolic powers) treated as independent indeterminates; (4) for sin, cos, tan, sinh, cosh, tanh and exp of Q(i)-linear arguments, the exponential form: each monomial m of the arguments gets variables exp(m/L) and exp(i m/L), and a − b becomes a rational function of them (`trig_identity`). A zero form proves equality.
- `False` is returned only with a witness: an integer point where both sides are defined and either become different exact numbers or have a difference whose ball (arb) excludes zero, which is a proof (`witness` maps symbol names to integers; points come from a deterministic pseudo-random sequence).
- Otherwise the answer is `Unknown` — never a guess: identities between other atoms (Γ(x + 1) = x Γ(x)) give `Unknown`, never a wrong `False`.
- With `evidence=True` the answer is a dict {value, trust, witness, method}: `trust` is `"certified"` for every decision (`True` by exact computation, `False` from a witness point checked in the symbols' assumption domain or a ball that excludes zero; a separate trusted checker does not exist yet) and `None` for `Unknown`; `method` names the step of the ladder that decided.
- `budget=Budget(seconds=s)` bounds the time (raises `TimeBudgetExceeded`). Numerical evaluation never decides `True`; it decides `False` only through a ball that excludes zero.
- Mathematica: `PossibleZeroQ[a - b]` or `Simplify[a == b]`, but with three explicit outcomes.

## Examples

### Basic examples

```python
equivalent((x + 1)**2, x**2 + 2*x + 1)
```
```text
= True
```

```python
equivalent((x + 1)**2, x**2 + 1)
```
```text
= False
```

```python
equivalent(x + 1, x + 2), equivalent(sin(x) + 1, sin(x))
```
```text
= (False, False)
```

```python
equivalent(sin(x)**2 + cos(x)**2, 1)
```
```text
= True
```

```ws
equivalent(sqrt(8), 2*sqrt(2))
```
```text
true
```

### Scope

```python
equivalent(sin(x)*(x + 1), x*sin(x) + sin(x))
```
```text
= True
```

```python
equivalent(exp(2*x), exp(x)**2)
```
```text
= True
```

```python
equivalent((x + y)**30, expand((x + y)**30))
```
```text
= True
```

### Options

```python
equivalent((x + 1)**2, x**2 + 1, evidence=True)
```
```text
= {'value': False, 'trust': 'certified', 'witness': {'x': -5}, 'method': 'witness in the assumption domain'}
```

```python
equivalent(1/(x - 1) - 1/(x + 1), 2/(x**2 - 1), evidence=True)['method']
```
```text
= rational canonical form
```

```python
equivalent((x + 1)**2, x**2 + 2*x + 1, method='auto')
```
```text
= True
```

### Applications

Test with `is`, because Unknown has no truth value:


```python
r = equivalent(gamma(x + 1), x*gamma(x))
'proved' if r is True else 'refuted' if r is False else 'undecided'
```
```text
= undecided
```

Trigonometric identities are decided through exponential forms:


```python
equivalent(cos(3*x), 4*cos(x)**3 - 3*cos(x)), equivalent(tan(2*x), 2*tan(x)/(1 - tan(x)**2))
```
```text
= (True, True)
```

### Properties and relations

== is structural only:


```python
(x + 1)**2 == x**2 + 2*x + 1
```
```text
= False
```

### Possible issues

```python
# raises
bool(equivalent(gamma(x + 1), x*gamma(x)))
```
```text
! TypeError: Unknown has no truth value; test with `is True` / `is Unknown`
```

Principal branches matter: sqrt(x^2) is not x (refuted at a negative point):


```python
equivalent(sqrt(x**2), x, evidence=True)
```
```text
= {'value': False, 'trust': 'certified', 'witness': {'x': -5}, 'method': 'witness in the assumption domain (ball arithmetic)'}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `context` | Context \| None | `None` | the Context to build in (None: the default context) |
| `method` | str | `'auto'` | Only 'auto' (default) is available, the fixed decision ladder; any other value raises UnsupportedDomainError. |
| `budget` | Budget \| None | `None` | a `Budget` (terms, seconds, nodes) limiting the work; exceeding it raises `BudgetExceeded` with `.partial` |
| `evidence` | bool | `False` | When True the result is a dictionary {value, trust, witness, method} instead of the bare True, False or Unknown, giving the certification level, a witness point for False, and the decision step used; False (default) returns the bare value. |

## Algorithms and credits

- Canonical rational form over Q(i) (see `together`): multivariate polynomial arithmetic and gcds in
  [FLINT](https://flintlib.org) (`fmpz_mpoly`).
- Refutation by exact evaluation at random points is the Schwartz–Zippel idea (J. T. Schwartz, *Fast
  probabilistic algorithms for verification of polynomial identities*, J. ACM 27 (1980),
  [doi:10.1145/322217.322225](https://doi.org/10.1145/322217.322225); R. Zippel, EUROSAM 1979), used
  here only in the safe direction: a point where the sides differ is a proof of `False`.

## Related functions

[`Unknown`](Unknown.md) · [`Expr`](Expr.md) · [`together`](together.md) · [`canonical`](canonical.md) · [`simplify`](simplify.md) · [`budget`](budget.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
