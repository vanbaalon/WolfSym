# WolfSymb kernel semantics

Version 0.1, 22 October 2026. This is the contract the scalar kernel is implemented and tested against. Where this document and the code disagree, the code has a bug.

## 1. Objects and identity

1. Every expression belongs to exactly one **context**. A context is immutable: characteristic (only 0 in v0.1) and a map of conventions. `context(**settings)` returns the same context for the same settings. Contexts live for the whole process.
2. Every node is **interned** in its context. Within a context, two expressions are L0-equal exactly when they are the same node; Python `==` compares L0 structure, returns a `bool`, and is consistent with `__hash__`.
3. Expressions from different contexts are never equal, and combining them raises `ContextMismatchError`.
4. A **symbol** is identified by (name, assumptions, context). Names match `[A-Za-z][A-Za-z0-9]*`: `_` is reserved for FacetIR indices (`a_k`). The names `I`, `pi`, `inf` and `EulerGamma` are protected. The assumptions are `real`, `positive`, `negative`, `nonnegative`, `nonzero` and `integer`. They are closed under implication (`positive` implies `real`, `nonzero` and `nonnegative`), so `symbol("x", positive=True) == symbol("x", positive=True, real=True)`. Contradictory sets raise `AssumptionError`.
5. A **function head** is a declaration identified by name and arity. Re-declaring it with the same arity returns the same head; a different arity raises `DeclarationConflictError`. The built-in heads are `exp`, `log`, `sin`, `cos`, `tan`, `sinh`, `cosh`, `tanh`, `asin`, `acos`, `atan`, `asinh`, `acosh`, `atanh`, `Gamma`, `zeta` and `polygamma(n, x)`. Derivatives of heads are heads too: `Derivative[n1, …, nk][f]`.
6. **Canonical order** depends only on node kind, names, numeric values and structure, never on addresses, hash values, hash seeds or declaration counters. Serialised output is byte-identical across processes, hash seeds, thread counts and machines.

## 2. Numbers

- Numbers are exact elements of ℚ(i), stored as pairs of reduced FLINT rationals. Python floats and complex numbers are never converted and raise `ExactnessError`; FacetIR and Mathematica real literals do the same.
- Division by zero and `0^(-n)` raise `DivisionByZeroError` (also a Python `ZeroDivisionError`).

## 3. Node kinds

`Number`, `Constant` (π, γ_E), `Symbol`, `Call(head, args)`, `Pow(base, exp)`, `Mul(coeff, factors)` and `Add(constant, coeffs, terms)`. The kinds `OrderedMul` and `SuperMul` are reserved for operator algebras and are not constructed in v0.1. The constant e is the call `exp(1)`.

## 4. L0: the normal form applied by every constructor

L0 is cheap, terminating and idempotent: `canonical(e) == e` for every constructed `e`. It makes no attempt at completeness; `expand`, `together`, `factor` and the like are explicit operations.

| Node | Rules |
|---|---|
| **Add** | Flatten nested sums. Numeric multiples of sums are flattened too (`x + 2*(x + y) → 3*x + 2*y`). Fold numbers into one constant. Split each term into coefficient and rest, combine equal rests and drop zero terms. The result depends only on the multiset of flattened terms. |
| **Mul** | Flatten nested products and fold numbers into the coefficient. Combine equal bases, `x^a * x^b → x^(a+b)` (valid for principal powers whenever x ≠ 0), with `exp(a)*exp(b) → exp(a+b)`. A zero factor gives 0. **No distribution**: `2*(x + y)` stays a product, so the result depends only on the multiset of factors, whatever the grouping. |
| **Pow** | `x^0 → 1` (including `0^0 = 1`), `x^1 → x`, `1^a → 1`. A number to an integer power is folded exactly. `(x^a)^n → x^(a n)` for integer n, and for any n when a is a rational in (−1, 1]. `(x*y)^n → x^n * y^n` for integer n. `(c*x)^a → c^a * x^a` for a positive rational c. `exp(a)^n → exp(n a)` for integer n, or when a is a real number. **Never** `(x^2)^(1/2) → x`. |
| **Radicals** | For a rational base and a non-integer rational exponent: an exact coefficient times prime powers with exponents in (0, 1), `sqrt(12) → 2*sqrt(3)` and `sqrt(6) → sqrt(2)*sqrt(3)`. A negative base splits as `(−1)^r |b|^r`, with `(−1)^r` reduced to r in (−1, 1]: `sqrt(-1) → I`, `(−1)^(3/2) → −I`, `(−8)^(1/3) → 2*(−1)^(1/3)`. Integers above 2^128 are not factored and stay unsplit. |
| **Call** | Arity is checked (`ArityError`). Trivial exact values: `exp(0)`, `log(1)`, `log(exp(1))`, `exp(log(x)) → x`, `sin(0)`, `cos(0)`, `Gamma(n)` for 1 ≤ n ≤ 1000, and so on. Odd functions (`sin`, `tan`, `sinh`, `tanh`, `asin`, `atan`, `asinh`, `atanh`) take the sign out, and even functions (`cos`, `cosh`) drop it, using the sign convention below. `log(r) → −log(1/r)` for a rational 0 < r < 1. Nothing else is evaluated: `zeta(2)` stays `zeta(2)`, and `log(6)` is not split. |

**Sign convention** for odd and even functions: a number is negative by the sign of its real part, or of its imaginary part when the real part is 0. A product is negative by its coefficient, and a sum by the coefficient of its leading term. Negation always flips this sign, so `atan(1 − x)` and `−atan(x − 1)` reach the same form.

**Order of terms and factors.** Factors are sorted by base, then exponent. Terms are sorted graded-lexicographically, highest total degree first (`x^2, x*y, x, y`). Printers show the constant last and lead with a positive term (`1 - x`, `y - x^2`).

## 5. Operations

| Operation | Contract |
|---|---|
| `expand(e, max_terms)` | Distributes products and positive integer powers of sums over ℚ(i). It does not descend into function arguments, and denominators that are sums stay atoms. An expression with nothing to distribute is returned unchanged. It estimates the output size first and raises `ExpansionBudgetExceeded` (with `.partial`) before allocating beyond the budget. |
| `together(e)`, `cancel(e)` | The **canonical rational form** over ℚ(i), with non-rational atoms (calls, radicals, symbolic powers) as independent indeterminates. The form is (A + i·B)/D with A, B, D ∈ ℚ[atoms], gcd(A, B, D) = 1 over ℚ, and D primitive with integer coefficients and a positive leading coefficient. It is unique, because the smallest real denominator is lcm(q, q̄) of the ℚ(i)-denominator q. |
| `fraction(e)` | (numerator, denominator) of the canonical form, with the numerator's rational content moved so both have integer coefficients: `fraction(x/2) == (x, 2)`. |
| `factor(e)` | Factorisation over ℚ. Non-real coefficients raise `UnsupportedDomainError` (Gaussian factorisation is not in v0.1). |
| `gcd_poly(f, g)` | Monic gcd over ℚ. |
| `diff(e, x, n)` | Exact differentiation on the shared graph. Derivatives of user functions are `Derivative[...]` heads. |
| `substitute(e, map)` | Simultaneous replacement of symbols only. |
| `replace(e, old, new)` | Structural replacement of subtrees, without patterns. |
| `equivalent(a, b)` | Tri-state answer. `True` when L0 or the canonical rational form proves equality (trust `exact`, uncertified until the trusted checker exists). `False` only with an exact rational witness point where both sides are defined and differ. `Unknown` otherwise; `bool(Unknown)` raises. |
| `evaluate(e, subs, backend)` | `"exact"` substitutes values; `"arb"` evaluates in ball arithmetic and raises the precision until the requested digits are reached. It is never used to decide exact equality. |

Parallel kernels use `set_threads(n)` worker threads (default: min(hardware threads, 4)). Results are byte-identical for every thread count.

### 5.1 Series, asymptotics and limits

A series of f at x = a (or x → +∞) is `prefactor · Σ c_k t^(k/den) + O(t^(end/den))` with t = x − a (t = 1/x at ∞).

- **Order** n keeps the terms with exponent ≤ n (Mathematica's `Series[f, {x, a, n}]`). With a prefactor, the order applies to the series part. `series(..., terms=k)` returns the first k nonzero terms instead.
- **Coefficients** are exact and canonical. They may contain parameters, constants (`log(2)`, `zeta(3)`, γ_E) and `log(x)` (logarithmic terms). Exponents may be fractional (Puiseux series).
- **Prefactors** are non-analytic factors kept outside: `x^α` for symbolic α, and `exp(P)` for a principal part P. Sums of terms with different prefactors are not supported.
- **Laziness.** Coefficients are computed on demand. When terms cancel, more terms are computed; there is no order guessing and no restart.
- **Fast path.** Numeric expressions at high orders (≥ 24) use FLINT's quasi-linear truncated series arithmetic. It falls back to the lazy engine outside its vocabulary.
- **Branches.** Expansions assume t → 0⁺ along the real axis, with principal branches.
- **Special functions.** `Gamma` at positive integers expands in γ_E and ζ values; at non-positive integers it has poles. `polygamma`, `zeta` and user functions expand through their derivatives.
- **Not yet:** Stirling asymptotics of `Gamma` at ∞, `zeta` at s = 1, and essential singularities beyond `exp(P)`.

`limit(f, x, a, direction)` returns an expression, `oo`, `-oo`, `zoo` (complex infinity), `Indeterminate` (the limit does not exist: one-sided limits differ, or an oscillation persists) or `Unknown`.
- It works from the leading term of the lazy series.
- When expansion fails, a sound analysis of bounded and oscillating terms applies:
  - bounded + (→ ±∞) gives ±∞;
  - bounded × (→ 0) gives 0;
  - a single oscillating term plus terms with finite limits has no limit.
- Anything less clear-cut is `Unknown`, never a guess.

### 5.2 Kernel entry point

`run(text, dialect)` evaluates operations written in FacetIR or in Mathematica syntax. It returns an expression, a series, a limit value or a numerical ball.

| FacetIR | Mathematica |
|---|---|
| `series[x -> a](f) @ need(order(n))` | `Series[f, {x, a, n}]` |
| `lim[x -> a](f) @ from(above)` | `Limit[f, x -> a, Direction -> "FromAbove"]` |
| `normal(S)` | `Normal[S]` |
| `seriesCoefficient(f, x, a, n)` | `SeriesCoefficient[f, {x, a, n}]` |
| `expand(e)`, `together(e)`, `cancel(e)`, `factor(e)` | `Expand[e]`, `Together[e]`, `Cancel[e]`, `Factor[e]` |
| `N(e) @ need(digits(d))` | `N[e, d]` |

Series print in FacetIR as terms in ascending powers of t followed by `O(t^end)`, and in Mathematica as the exact `SeriesData[x, x0, {c...}, nmin, nmax, den]`.

## 6. Syntax

WolfSymb has no syntax of its own. Text is **FacetIR** ([github.com/vanbaalon/facet-ir](https://github.com/vanbaalon/facet-ir)). Readers and printers cover its Surface, Strict, Core and Object projections; LaTeX is output only. The mapping:

| WolfSymb | FacetIR |
|---|---|
| sum, product, power | `+`, `*`, `^`; Surface printing uses `-`, `/` and `sqrt` |
| rational p/q | `rat` atom `p/q` (Core and Object), `rat(p, q)` (Strict), `p/q` (Surface) |
| i, π, γ_E, e | `I`, `pi`, `EulerGamma`, `exp(1)` |
| derivative of a user function | `diff[x](f(x, y))` when the arguments are distinct symbols, else `fderiv(f, seq{n...}, args...)` |

- Reading applies L0 only. The one exception is `diff[...](...)`, which is evaluated, because a derivative of a general expression has no unevaluated form in the kernel.
- FacetIR heads outside this vocabulary (binders, sets, `rule`, `@`-attributes) and operation heads (`simplify`, `expand`, …) raise `UnsupportedInterchangeError` and are never guessed.
- Parsing declares unknown functions in the target context; `strict=True` makes unknown names errors instead.
- FacetIR's unary minus binds to a primary: `-x^2` reads as `(-x)^2`.

**Mathematica syntax** is an option. Use the `"mathematica"` and `"fullform"` projections, `from_mathematica` and `to_mathematica`, or `set_syntax("mathematica")` (or `with syntax("mathematica"):`), which switches display and the default parse dialect. This is presentation only and never part of identity. The reader accepts:
- InputForm and FullForm, with implicit multiplication;
- `f'[x]` primes and `Derivative[...]`;
- `D[e, x]`, `D[e, {x, n}]` and `D[e, x, y]`, which are evaluated;
- Greek named characters, `\[Alpha]` ↔ `alpha`.

Operation heads such as `Expand[...]` are rejected.

## 7. Serialisation

Deterministic CBOR with schema version 1. Nodes are listed in post-order (children before parents), so sharing is preserved. The decoder is bounded by `max_bytes`, validates every field (canonical rationals, UTF-8 text, backward references only), rebuilds through the L0 constructors and never executes code. Malformed input raises `DeserializationError`.

## 8. Errors

Every error derives from `WolfSymbError` and carries a stable code:

`E_PARSE`, `E_DESERIALIZATION`, `E_ARITY`, `E_DECLARATION_CONFLICT`, `E_ASSUMPTION`, `E_CONTEXT_MISMATCH`, `E_EXACTNESS`, `E_DIVISION_BY_ZERO`, `E_UNSUPPORTED_DOMAIN`, `E_UNSUPPORTED_INTERCHANGE`, `E_CONVENTION_REQUIRED`, `E_NUMERICAL_PRECISION`, `E_BUDGET_EXPANSION`, `E_BUDGET_TIME`.

Codes are part of the versioned API.

## 9. Known limitations of v0.1

- Characteristic p contexts are not supported, and neither are infinity, series, algebras with relations, indices, or Gaussian factorisation and gcd.
- Atoms are treated as algebraically independent in canonical rational forms, so identities among them (`sin^2 + cos^2 = 1`, `exp(2x) = exp(x)^2`) give `Unknown`, never a wrong `False`.
- Budgets limit term counts; time budgets are declared but not yet enforced.
