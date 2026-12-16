# WolfSymb kernel semantics

Version 0.1, 22 October 2026, updated 26 October 2026. This is the contract the scalar kernel is implemented and tested against. Where this document and the code disagree, the code has a bug.

## 1. Objects and identity

1. Every expression belongs to exactly one **context**. A context is immutable: a characteristic (0 or a word-size prime p; see below) and a map of conventions. `context(**settings)` returns the same context for the same settings. Contexts live for the whole process.
2. Every node is **interned** in its context. Within a context, two expressions are L0-equal exactly when they are the same node; Python `==` compares L0 structure, returns a `bool`, and is consistent with `__hash__`.
3. Expressions from different contexts are never equal, and combining them raises `ContextMismatchError`.
4. A **symbol** is identified by (name, assumptions, context). Names match `[A-Za-z][A-Za-z0-9]*`: `_` is reserved for FacetIR indices (`a_k`). The names `I`, `pi`, `inf` and `EulerGamma` are protected. The assumptions are `real`, `positive`, `negative`, `nonnegative`, `nonzero` and `integer`. They are closed under implication (`positive` implies `real`, `nonzero` and `nonnegative`), so `symbol("x", positive=True) == symbol("x", positive=True, real=True)`. Contradictory sets raise `AssumptionError`.
5. A **function head** is a declaration identified by name and arity. Re-declaring it with the same arity returns the same head; the same name with another arity is a different function (`f(x)` and `f(x, y)` coexist, as in Mathematica). Declaring a built-in name with the wrong arity raises `DeclarationConflictError`. The built-in heads are `exp`, `log`, `sin`, `cos`, `tan`, `sec`, `csc`, `cot`, `sinh`, `cosh`, `tanh`, `sech`, `csch`, `coth`, `asin`, `acos`, `atan`, `asinh`, `acosh`, `atanh`, `Gamma`, `zeta` and `polygamma(n, x)` (and the special functions of the function catalogue). Derivatives of heads are heads too: `Derivative[n1, …, nk][f]`.
6. **Canonical order** depends only on node kind, names, numeric values and structure, never on addresses, hash values, hash seeds or declaration counters. Serialised output is byte-identical across processes, hash seeds, thread counts and machines.

**Characteristic p.** `context(characteristic=p)` with p a word-size prime makes the polynomial layer work over F_p for expressions of that context: `expand`, `together`, `cancel`, `factor`, `gcd_poly` and `solve_linear`. An explicit `modulus=` argument takes precedence. Expression constructors still do exact arithmetic over ℚ(i), so `2 + 5` is `7`, not `0`. Reduction modulo p happens in the polynomial operations, as with Mathematica's `Modulus -> p` option.

## 2. Numbers

- Numbers are exact elements of ℚ(i), stored as pairs of reduced FLINT rationals. Python floats and complex numbers are never converted and raise `ExactnessError`; FacetIR and Mathematica real literals do the same.
- Division by zero and `0^(-n)` raise `DivisionByZeroError` (also a Python `ZeroDivisionError`).

## 3. Node kinds

`Number`, `Constant` (π, γ_E), `Symbol`, `Call(head, args)`, `Pow(base, exp)`, `Mul(coeff, factors)` and `Add(constant, coeffs, terms)`. The kinds `OrderedMul` and `SuperMul` are reserved and not constructed. The constant e is the call `exp(1)`.

The **noncommutative product** is the reserved variadic head `ncmul` (Mathematica `NonCommutativeMultiply`, printed `a**b**c`). In expressions it is an ordinary call, so sums of `coefficient * ncmul(...)` carry algebra elements between systems. Its L0 rules flatten nested products and move numeric factors out, keeping the order of the rest: `ncmul(2*a, ncmul(b, 3), c) → 6*ncmul(a, b, c)` and `ncmul(a) → a`. `diff` applies the ordered product rule. Algebra arithmetic happens in `algebra(...)` elements, never through the commutative `Mul` (§5.4).

## 4. L0: the normal form applied by every constructor

L0 is cheap, terminating and idempotent: `canonical(e) == e` for every constructed `e`. It makes no attempt at completeness; `expand`, `together`, `factor` and the like are explicit operations.

| Node | Rules |
|---|---|
| **Add** | Flatten nested sums. Numeric multiples of sums are flattened too (`x + 2*(x + y) → 3*x + 2*y`). Fold numbers into one constant. Split each term into coefficient and rest, combine equal rests and drop zero terms. The result depends only on the multiset of flattened terms. |
| **Mul** | Flatten nested products and fold numbers into the coefficient. Combine equal bases, `x^a * x^b → x^(a+b)` (valid for principal powers whenever x ≠ 0), with `exp(a)*exp(b) → exp(a+b)`. A zero factor gives 0. **No distribution**: `2*(x + y)` stays a product, so the result depends only on the multiset of factors, whatever the grouping. |
| **Pow** | `x^0 → 1` (including `0^0 = 1`), `x^1 → x`, `1^a → 1`. A number to an integer power is folded exactly. `(x^a)^n → x^(a n)` for integer n, and for any n when a is a rational in (−1, 1]. `(x*y)^n → x^n * y^n` for integer n. `(c*x)^a → c^a * x^a` for a positive rational c. `exp(a)^n → exp(n a)` for integer n, or when a is a real number. **Never** `(x^2)^(1/2) → x`. |
| **Radicals** | For a rational base and a non-integer rational exponent: an exact coefficient times prime powers with exponents in (0, 1), `sqrt(12) → 2*sqrt(3)` and `sqrt(6) → sqrt(2)*sqrt(3)`. A negative base splits as `(−1)^r |b|^r`, with `(−1)^r` reduced to r in (−1, 1]: `sqrt(-1) → I`, `(−1)^(3/2) → −I`, `(−8)^(1/3) → 2*(−1)^(1/3)`. Integers above 2^128 are not factored and stay unsplit. |
| **Call** | Arity is checked (`ArityError`). Trivial exact values: `exp(0)`, `log(1)`, `log(exp(1))`, `exp(log(x)) → x`, `sin(0)`, `cos(0)`, `Gamma(n)` for 1 ≤ n ≤ 1000, and so on. `sin`, `cos`, `tan`, `sec`, `csc`, `cot` at rational multiples of π with denominator 1, 2, 3, 4 or 6 (where finite), and `asin`, `acos`, `atan` at the corresponding values (`asin(1/2) = π/6`, `acos(0) = π/2`, `atan(1) = π/4`, `atan(√3) = π/3`; a structural match on canonical radicals). Odd functions (`sin`, `tan`, `csc`, `cot`, `sinh`, `tanh`, `csch`, `coth`, `asin`, `atan`, `asinh`, `atanh`) take the sign out, and even functions (`cos`, `sec`, `cosh`, `sech`) drop it, using the sign convention below. `log(r) → −log(1/r)` for a rational 0 < r < 1. Nothing else is evaluated: `zeta(2)` stays `zeta(2)`, and `log(6)` is not split. |

**L0 or simplify.** A value is folded at construction only when the test is cheap and terminating (a lookup on the
structure of the arguments) and the result is not larger than the call. Values that need nested radicals or a
search stay for `simplify` (`wolfsymb.trig.exact_values`): sin, cos, tan, sec, csc, cot at denominators 5, 8, 10,
12 (`sin(π/12) = (√6 − √2)/4`, `cos(π/5) = (1 + √5)/4`), the inverse functions at those values
(`atan(2 − √3) = π/12`), and `polygamma(1, 1/4) = π² + 8 Catalan`, `polygamma(1, 3/4) = π² − 8 Catalan`.
The constants are `pi`, `E` (= `exp(1)`), `EulerGamma` and `Catalan` (Catalan's G = 0.9159655941…).

**Sign convention** for odd and even functions: a number is negative by the sign of its real part, or of its imaginary part when the real part is 0. A product is negative by its coefficient, and a sum by the coefficient of its leading term. Negation always flips this sign, so `atan(1 − x)` and `−atan(x − 1)` reach the same form.

**Order of terms and factors.** Factors are sorted by base, then exponent. Terms are sorted graded-lexicographically, highest total degree first (`x^2, x*y, x, y`). Printers show the constant last and lead with a positive term (`1 - x`, `y - x^2`).

**Removable points in L0.** Combining equal bases cancels identical factors, so (x − 1)(x + 1)/(x − 1) is constructed as x + 1, as in Mathematica. This drops the removable point x = 1 at construction time. Operations that cancel non-identical factors (`together`, `cancel`, `simplify`) report the cancelled factors through `simplify(..., report=True)["conditions"]`.

## 5. Operations

| Operation | Contract |
|---|---|
| `expand(e, max_terms)` | Distributes products and positive integer powers of sums over ℚ(i). It does not descend into function arguments, and denominators that are sums stay atoms. An expression with nothing to distribute is returned unchanged. It estimates the output size first and raises `ExpansionBudgetExceeded` (with `.partial`) before allocating beyond the budget. |
| `together(e)`, `cancel(e)` | The **canonical rational form** over ℚ(i), with non-rational atoms (calls, radicals, symbolic powers) as independent indeterminates. The form is (A + i·B)/D with A, B, D ∈ ℚ[atoms], gcd(A, B, D) = 1 over ℚ, and D primitive with integer coefficients and a positive leading coefficient. It is unique, because the smallest real denominator is lcm(q, q̄) of the ℚ(i)-denominator q. |
| `fraction(e)` | (numerator, denominator) of the canonical form, with the numerator's rational content moved so both have integer coefficients: `fraction(x/2) == (x, 2)`. |
| `factor(e, gaussian=False)` | Factorisation over ℚ for real coefficients. Over ℚ(i) when a coefficient is non-real or `gaussian=True`: monic irreducible factors times a Gaussian constant, `x^2 + 1 → (x - I)*(x + I)`. It uses Trager's norm method with a modular ℚ(i) gcd, and each factor is certified irreducible by its norm. |
| `expand`, `together`, `factor`, `gcd_poly` with `modulus=p` | The same operations over F_p for a word-size prime p (Mathematica's `Modulus -> p`), on FLINT's `nmod_mpoly`. Rational coefficients are reduced mod p, and a denominator divisible by p raises `DivisionByZeroError`. Coefficients come out in 0 … p−1, and `together` has a monic denominator. `solve_linear(..., modulus=p)` solves over F_p. Algebras with `characteristic=p` accept symbolic coefficients, normalised by `together(…, modulus=p)`. |
| `gcd_poly(f, g)` | Monic gcd over ℚ, or over ℚ(i) when a coefficient is non-real. The ℚ(i) gcd is modular: primes p ≡ 1 (mod 4) with both square roots of −1, then CRT, rational reconstruction and exact trial division. |
| `diff(e, x, n)` | Exact differentiation on the shared graph. Derivatives of user functions are `Derivative[...]` heads. For n ≥ 2, all orders are computed at once with Leibniz' rule and the recurrences from the first-order ODEs of powers, `exp`, `log`, `sin` and `cos`, which gives compact results. |
| `gradient`, `hessian`, `jacobian` | `gradient` uses reverse mode: adjoints are propagated from the root once, so the cost does not grow with the number of variables. `hessian` applies reverse mode over the gradient and is filled symmetrically. `jacobian` uses forward mode per row, sharing one traversal between the row's variables; matrices with at least 10⁵ entries run in parallel. |
| `substitute(e, map)` | Simultaneous replacement of symbols only. |
| `replace(e, old, new)` | Structural replacement of subtrees, without patterns. |
| `equivalent(a, b)` | Tri-state answer. `True` when L0, the canonical rational form (non-rational atoms as independent indeterminates) or, for trigonometric, hyperbolic and exponential functions of ℚ(i)-linear arguments, the exponential form proves equality. `False` only with a witness point in the symbols' assumption domain where both sides are defined and differ (exactly, or by a ball that excludes zero). `Unknown` otherwise; `bool(Unknown)` raises. With `evidence=True` the answer carries `trust` (`"certified"` for every decision, `None` for `Unknown`; there is no separate trusted checker yet), the witness and the deciding step. |
| `evaluate(e, subs, backend)` | `"exact"` substitutes values; `"arb"` evaluates in ball arithmetic and raises the precision until the requested digits are reached. It is never used to decide exact equality. |

Parallel kernels use `set_threads(n)` worker threads (default: min(hardware threads, 4)). Results are byte-identical for every thread count. The parallel term engine expands a sum of at least 64 terms in chunks on the worker threads (8 threads: 3.4× on a sum of 128 products) and adds the canonical parts. Operations whose work per term is small (`substitute`, `diff`) stay serial, because shared interning made them slower in parallel.

### 5.1 Series, asymptotics and limits

A series of f at x = a (or x → +∞) is `prefactor · Σ c_k t^(k/den) + O(t^(end/den))` with t = x − a (t = 1/x at ∞).

- **Order** n keeps the terms with exponent ≤ n (Mathematica's `Series[f, {x, a, n}]`). With a prefactor, the order applies to the series part. `series(..., terms=k)` returns the first k nonzero terms instead.
- **Coefficients** are exact and canonical. They may contain parameters, constants (`log(2)`, `zeta(3)`, γ_E) and `log(x)` (logarithmic terms). Exponents may be fractional (Puiseux series).
- **Prefactors** are non-analytic factors kept outside: `x^α` for symbolic α, and `exp(P)` for a principal part P. Sums of terms with different prefactors expand into a `SeriesSum` (see *Mixed prefactors* below).
- **Laziness.** Coefficients are computed on demand. When terms cancel, more terms are computed; there is no order guessing and no restart.
- **Fast path.** Numeric expressions at high orders (≥ 24) use FLINT's quasi-linear truncated series arithmetic. It falls back to the lazy engine outside its vocabulary.
- **Branches.** Expansions assume t → 0⁺ along the real axis, with principal branches.
- **Special functions.**
  - `Gamma` at positive integers expands in γ_E and ζ values; at non-positive integers it has poles.
  - At an infinite argument, `Gamma` uses Stirling's series, log Γ(a) = (a − ½) log a − a + ½ log 2π + Σ B₂ₖ/(2k(2k−1) a^(2k−1)). The divergent part becomes the prefactor (`Γ(u) → exp(u(log u − 1)) · √(2π)/√u · (1 + 1/(12u) + …)`), and ratios such as Γ(u + a)/Γ(u + b) give u^(a−b)(1 + …).
  - `polygamma(m, a)` at an infinite argument uses its Bernoulli asymptotic series; elsewhere it expands through derivatives, like `zeta` and user functions.
  - `zeta` at s = 1 is 1/(s − 1) + Σ (−1)ⁿ γₙ (s − 1)ⁿ/n!, with the Stieltjes constants `stieltjesGamma(n)` (Mathematica `StieltjesGamma`, evaluated numerically by arb; `stieltjesGamma(0)` is `EulerGamma`).
- **L0 for exp.** `exp(q log z + rest)` → z^q · exp(rest) for rational q, which is the principal power by definition.
- **Inverse series.** `inverse_series(s, var)` (Mathematica's `InverseSeries`) gives x as a series in `var` at b0, for s = b0 + b1 (x − a) + … with b1 ≠ 0. Numeric coefficients use FLINT's fast reversion; symbolic coefficients use a fixed-point iteration.
- **Mixed prefactors.** A sum whose terms have different non-analytic prefactors expands into a `SeriesSum`: one series per prefactor, for example `exp(1/x)*(1 + …) + x^α*(1 + …) + (x − x³/6 + …)`.
- **Essential singularities.** `exp` of a non-analytic argument (such as exp(exp(1/x))) keeps the whole function as an exact prefactor.
- **Limits** of sums whose terms tend to opposite infinities: a term with exponential growth (prefactor exp(P), P → +∞) beats any power. Other cases stay `Unknown`.

`limit(f, x, a, direction)` returns an expression, `oo`, `-oo`, `DirectedInfinity(z)` (|f| → ∞ in the complex direction z, like Mathematica's `DirectedInfinity[z]`), `zoo` (complex infinity with no known direction), `Indeterminate` (the limit does not exist: one-sided limits differ, or an oscillation persists) or `Unknown`.
- It works from the leading term of the lazy series.
- When expansion fails, a sound analysis of bounded and oscillating terms applies:
  - bounded + (→ ±∞) gives ±∞;
  - bounded × (→ 0) gives 0;
  - a single oscillating term plus terms with finite limits has no limit.
- Anything less clear-cut is `Unknown`, never a guess.

### 5.3 Commutative quotient rings

`solve(equations, unknowns)` returns the solutions of a zero-dimensional system with rational coefficients through a rational univariate representation: a linear form t of the unknowns (the last unknown when it generates the quotient algebra, otherwise a random combination), the squarefree polynomial m with m(t) = 0, and unknown = g(t)/m'(t). It is computed modulo primes from the degrevlex basis (multiplication matrix of t, Berlekamp–Massey, generating-series numerators) and accepted when a further prime reproduces it. `len` counts distinct solutions, `dimension` counts them with multiplicity (the multiplicity of a solution is that of its t-value as a root of the minimal polynomial of t). Exact values are rationals, square roots, or `AlgebraicNumber` (a polynomial in a numbered root of an irreducible factor of m, numbered as Mathematica's `Root`); numerical values are certified balls. Gaussian coefficients are supported (primes p ≡ 1 mod 4, both embeddings of i; certified complex roots by `acb_poly_find_roots`); for them `real()` returns the solutions whose coordinates are real to the requested accuracy, marked `certified=False`. Systems with parameters (symbols that are not unknowns) and positive-dimensional systems (the independent unknowns, from `ideal_dimension`, join the parameters) return `ParametricSolutions`: the generic solutions over ℚ(parameters) from a lex basis in shape position, with sufficient `conditions` (polynomials in the parameters; where none vanishes the generic solutions are exactly the solutions), `cases()` for the special values and `at(values)` for a specialisation.

`quotient_ring(generators, relations, order="lex")` is K[x₁, …, xₙ]/(relations) over K = ℚ(i)(parameters). Every symbol or atom that is not a generator is a **parameter**, so dividing by g or by u + i/2 is allowed; an atom that contains a generator, such as `sin(x)` or `sqrt(x)`, is rejected.

- **Basis.** A reduced Gröbner basis over K in the order `lex` (first generator most significant), `deglex` or `degrevlex`. With coefficients in ℚ(i) (no parameters) it is computed by F4 modulo 31-bit primes (Gaussian coefficients through primes p ≡ 1 mod 4 and both embeddings of i), lifted by Chinese remaindering and rational reconstruction, and accepted when a further prime reproduces it; the first prime's trace is replayed for the others. This acceptance is probabilistic: a wrong basis would need that prime to be unlucky in the same way. With one parameter (real coefficients) it is computed by evaluation and interpolation: the F4 run is learned once at a random value of the parameter modulo a prime and replayed at many values and primes; each coefficient is reconstructed as a rational function of the parameter, lifted over the primes, and checked by an independent run at a fresh prime and value. With two or three real parameters the same interpolation runs recursively (in the first parameter with the others fixed, then each numerator and monic-denominator coefficient in the next one). With more parameters, or Gaussian coefficients and parameters, the basis is computed by fraction-free Buchberger over K (product and chain criteria). `groebner_basis(polys, gens, order, modulus=None)` returns the same basis (over ℚ and F_p with leading coefficient 1).
- **External engines.** `backend="msolve"` (rational coefficients, no parameters, degrevlex) or `backend="singular"` (parameters allowed, any order, real coefficients) hand the computation to that tool on request; `backend="auto"` is always the built-in engine. A returned basis is trusted, and the kernel checks that every relation reduces to zero modulo it. Elements are primitive polynomials with real leading coefficients. It agrees with Mathematica's `GroebnerBasis[..., CoefficientDomain -> RationalFunctions]` up to factors in K.
- **`reduce(e)` is canonical.** The numerator is reduced modulo the basis and sits over a denominator in the parameters only, which is real, primitive and has a positive leading coefficient. Two elements are equal in the ring exactly when their normal forms are identical. Denominators that contain generators are inverted in the ring. This needs a zero-dimensional quotient (linear algebra on the standard monomials, fraction-free) or an elimination-type basis (each element `c·xᵢ − tail`, with the tail free of leading generators). A zero divisor raises `DivisionByZeroError`. In any other quotient, `reduce` returns the reduced numerator over the reduced denominator, which is not canonical. `is_zero` and `equal` still decide equality, because a/b = 0 exactly when a lies in the ideal (with b not a zero divisor).
- **`dimension`, `standard_monomials()`** give the K-dimension and monomial basis when the quotient is zero-dimensional. **`minimal_polynomial(e, t)`** returns the minimal polynomial over K, with parameter denominators cleared. A trivial ideal (1 = 0) gives the zero ring.
- **`branch(gen, var, point, leading, order)`** returns the root of the generator's defining polynomial that has the given leading behaviour (for example u/g at u → ∞) as a series in the parameter `var`. Quadratics use the explicit root that matches. Other degrees use Newton–Puiseux: each next term comes from the Newton polygon of F(L + δ), with every coefficient's leading term read from the series engine. Puiseux exponents are allowed. Once the remaining root is simple, Newton finishes quadratically. When several roots continue the given leading terms (a multiple root that splits), the error asks for more leading terms, for example `leading=u + sqrt(u)`.
- **`series(e, var, point, order, branches)`** expands a ring element with generators replaced by chosen branches. The precision is **certified**: each generator becomes its truncation plus δ·t^end with a fresh symbol δ, and the truncations are lengthened until no requested coefficient depends on δ.

### 5.4 Noncommutative algebras

`algebra(generators, relations, ore=None, characteristic=0)` builds an algebra whose elements are finite sums `c_w · w` of words in the generators. Coefficients sit on the left and are exact numbers in ℚ(i) (or 𝔽ₚ), or canonical rational functions of parameters. Elements multiply with `*` and are always kept in normal form.

- **Generators** are named generators (`"a"`) and **indexed families** with integer labels (`"L(m)"`, `"J(a, m)"`). They are ordered by declaration, then by labels ascending; earlier generators come first in normal-ordered words. Words are ordered degree-lexicographically.
- **Relations** become rewrite rules:
  - `comm(X, Y) = R`, `anticomm(X, Y) = R` and `X*Y = λ*Y*X + R` are **exchange relations**. They may use pattern labels, as in `comm(L(m), L(n)) = (m - n)*L(m + n) + c/12*(m^3 - m)*delta(m + n)`, where `delta(k)` is 1 for k = 0 and 0 otherwise. An out-of-order pair X > Y rewrites to λ·Y X + R. An equal pair with λ ≠ 1 rewrites to R/(1 − λ), so `anticomm(g, g) = 2` gives g g → 1. Every instantiated rule must decrease the word order.
  - Any other `lhs = rhs` on concrete generators is reduced, then oriented by its leading word and normalised to a monic left-hand side. These rules are matched with an Aho–Corasick automaton.
- **Ore generators** act on coefficients: `ore={"S": ("u", I)}` gives S·f(u) = f(u + i)·S, and `ore={"D": ("x", "derivation")}` gives D·f(x) = f(x)·D + f′(x).
  - A shift and a derivation of the same variable on one generator is rejected, because it would not be a σ-derivation.
  - `check_confluence` also checks that every rule involving Ore generators is compatible with their action, comparing lhs·c and rhs·c for test coefficients c.
- **Coefficients from a quotient ring.** `algebra(..., coefficients=R)` reduces coefficients modulo a quotient ring, for example Zhukovsky variables as coefficients of shift operators. A generator whose relations involve the shift variable is an algebraic function of it, so an Ore operator refuses to move past it (`UnsupportedDomainError`) instead of treating it as a constant. Coefficients that reduce to expressions without such generators, such as `y + 1/y = u/g`, shift normally.
- **Reduction** rewrites the largest pending word first, combining like terms, so each word is rewritten once. Large products (at least 20000 term pairs) run on the worker threads, one chunk of the left factor each, and the parts are then merged. Splitting a reduction itself would lose the combining of like terms. Generator records and exchange rules are read without locks.
- **Normal forms are unique when the rewriting system is confluent.** `check_confluence(max_degree, label_range)` reduces every critical overlap two ways: overlaps and inclusions of word rules up to `max_degree`, and triples of family generators with labels in [−K, K]. It reports the failing words. `complete=True` runs a bounded Knuth–Bendix completion that adds the missing word rules. For families the check is bounded by the label window, so it cannot be a proof.
- **Built-in families:** `weyl_algebra` (optionally with modes), `lie_algebra` (PBW, from brackets), `clifford_algebra`, `grassmann_algebra`, `q_commuting_algebra`, `q_oscillator`, `shift_algebra` (with inverse), `differential_algebra`, `virasoro_algebra`.
- **Conversion.** `element.to_expr()` gives a sum of `coefficient * ncmul(...)`, and `A(expr)` reads one back. A commutative product of two generators is ambiguous and is rejected.

### 5.5 Weighted multivariate series

`series_weighted(e, {x: w, ...}, order, points)` keeps the terms of total weight ≤ order. Each variable has a positive rational weight and is expanded at its point (0 by default), or at ∞ where 1/x carries the weight. The result lists the homogeneous parts by weight. It is computed through a grading variable: x → a + t^w (x − a), or x → x t^(−w) at ∞, then expanded in t.

### 5.6 Linear systems

`solve_linear(equations, unknowns, method="auto")` solves exactly a system linear in the unknowns, with coefficients in ℚ(i)(parameters). Equations are expressions equal to zero, or `(lhs, rhs)` pairs. The result maps each pivot unknown to its value; the values may contain the free unknowns, which are listed in `free`. `rank` and `consistent` describe the system. An inconsistent system gives an empty result with `consistent == False`.

- **Numeric coefficients:**
  - Square, dense, real systems use FLINT's p-adic (Dixon) solver.
  - Other numeric systems use sparse Gaussian elimination modulo primes p ≡ 1 (mod 4). When i occurs, both square roots of −1 are used, so the Gaussian coefficients are recovered. Pivot sets agree across primes: unlucky primes are discarded, and a larger rank wins. Results are combined by CRT and rational reconstruction.
  - Sums of number × unknown terms are read directly from the expression, without polynomial conversion.
- **One parameter:** evaluation at random points modulo primes, univariate rational interpolation (extended Euclid on the interpolation polynomial), then CRT and rational reconstruction.
- **Several parameters:** exact Gauss–Jordan elimination over ℚ(i)(parameters) with every entry kept in canonical rational form, choosing the shortest pivot row.
- **Certification.** Every solution is checked exactly before it is returned (integer dot products for real numeric systems). The modular inconsistency verdict needs two primes of maximal rank that agree.
- `add(*terms)` and `mul(*factors)` build large sums and products in one step; Python's `sum()` adds one term at a time, which is quadratic.

### 5.7 Code generation and batch evaluation

`generate_code(outputs, inputs, target="c"|"cuda", complex=False)` emits a straight-line program over the expressions' shared DAG. It computes each common subexpression once, turns integer powers into multiplication chains, and uses √ for exponents ±½. The entry point is `void ws_eval(const double* in, double* out, long n)`: point k reads `in[k·nin…]` and writes `out[k·nout…]` (interleaved real and imaginary parts when `complex=True`). The CUDA target runs one thread per point.

`codegen.compile(outputs, inputs, complex=False, jacobian=False)` (also `ws.compile_expressions`) compiles the C program with the system compiler and caches the library by content. It returns a callable on arrays of shape (n, nin); with `jacobian=True` it also returns the (n, nout, nin) Jacobian. Large batches are split over threads. Built-in functions map to `<math.h>` and `<complex.h>`, with `Gamma` → `tgamma` for real arguments. User functions, `zeta` and `polygamma` raise `UnsupportedDomainError`.

### 5.8 Kernel entry point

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

**Mathematica.** The package `mathematica/WolfSymb.wl` defines one `W`-function per translated Mathematica function (`WIntegrate`, `WSum`, …), evaluated by a persistent WolfSymb session (`wolfsymb mathematica-server`); see [WolfSymb in Mathematica](mathematica.md).

**LibraryLink.** The library `WolfSymbLink` and the same package let Mathematica call the C++ kernel in-process, without Python.
- `WolfSymbRun[expr]` holds `expr` unevaluated, sends its InputForm to `run`, and reads back the result.
- The wrappers are `WSSeries`, `WSLimit`, `WSTogether`, `WSCancel`, `WSFactor`, `WSExpand` and `WSD`.
- Symbols that are not WolfSymb identifiers (Module variables such as `x$12`, symbols in other contexts) travel under temporary names and are mapped back.
- Errors give a `WolfSymb::err` message and `$Failed`.
- `mathematica/TestBridge.wl` holds the bridge tests.

### 5.9 Integration and summation

`integrate(f, x)` and `integrate(f, x, a, b)` (the guide is [integration and summation](definite-integration.md)):

- **Checked results.** An antiderivative is differentiated and compared with f before it is returned (exactly, or numerically for rewritings that hold by construction such as log B → log(B²)/2). A definite integral is compared with the numerical integral (certified Arb quadrature where it applies) at sample values of the parameters; a candidate that disagrees is discarded. `wolfsymb.definite.lastMethod()` names the method and trust of the last definite integral.
- **No constant of integration.** Antiderivatives of real integrands are real and continuous wherever the integrand is finite: logarithms of sign-changing functions become log(B²)/2, arctangents that jump where tan(x/2) passes through ∞ are rewritten; logarithms of polynomials keep their usual form (log x for 1/x). Rational functions give real logarithms and arctangents, or a `rootSum` over the poles (Mathematica's `RootSum`) when the roots have no compact radicals.
- **Non-elementary integrals.** With `special=True` (default) answers may contain erf, Ei, li, Si, Ci, Shi, Chi, Fresnel integrals, Li₂, 2F1 and elliptic integrals. With `special=False` an integral that the Risch algorithm proves non-elementary raises `NonElementaryError` (`E_NOT_ELEMENTARY`) with the proof in `err.data`.
- **Elliptic integrals** use Mathematica's parameter m = k²: `ellipticF(phi, m)`, `ellipticE(phi, m)`, `ellipticPi(n, phi, m)`, `ellipticK(m)`; principal values as Mathematica. `wolfsymb.elliptic.GR` converts from Gradshteyn–Ryzhik's modulus k. Legendre forms obtained by Carlson's reduction are valid on the region of the sample point (between the roots); `assume=` states the region.
- **Parameters.** `assume="a > b > 0"` (inequality chains, `&&`) fixes the region of the parameters; without it a region-dependent result is `piecewise(value, region, integral(...))` and a result valid only under a convergence condition is `piecewise(value, condition, divergent())`.
- **Principal values and poles.** An integral that diverges at simple poles on the real path returns its Cauchy principal value with the message `W_PRINCIPAL`. A non-integrable singularity inside the interval is refused (`UnsupportedDomainError`); the integral is not silently given a principal value.
- **Identification.** As a last resort a definite integral may be identified numerically: an integer relation with a basis of constants found at 50 digits and re-checked to 80 digits, reported with `W_IDENTIFIED`. Such a value is a numerical identification, not a proof.
- **Refusals.** When no method applies, `UnsupportedDomainError` names the most specific reason (divergence first); `err.data["refusals"]` lists every route's reason.
- **Sums.** `sum[k : a .. b](f)` in scripts and `wolfsymb.summation.closed_sum(f, k, a, b)` in Python give closed forms (polynomial, geometric, rational summands through polygamma and ζ(2j); hypergeometric terms by Gosper, Zeilberger with Hyper and the classical summation theorems; multisection with roots of unity). Infinite sums must converge, and the conditions of a summation theorem must be decided (`assume=`, or symbols declared positive); otherwise the hypergeometric head stays. Hypergeometric closed forms are checked at several values of the bound (exactly or numerically).

### 5.10 Hypergeometric functions

The heads `hypergeometric0F1`, `hypergeometric1F1`, `hypergeometricU`, `hypergeometric2F1`, `hypergeometricPFQ`, their `...Regularized` forms and `appellF1` … `appellF4` have Mathematica's names, argument order and principal values (the guide is [hypergeometric functions](hypergeometric.md)).

- **Branch cuts.** q+1Fq (2F1, 3F2, …) has the cut z ∈ (1, ∞) and is continuous from below there (the value at z = 3 is the limit from Im z < 0, as Mathematica and the DLMF); U has the cut (−∞, 0] and is continuous from above; the Appell heads use the radial continuation with cuts approached from below. `convention="mathematica"` matters only for the Appell heads, where it reproduces Mathematica's `AppellF3` sheet in the region where its rule is known.
- **Parameters.** The ordinary function raises `ParameterPole` (`E_PARAMETER_POLE`) at a lower parameter 0, −1, −2, … unless the series terminates first (an upper parameter −n gives a polynomial, Mathematica's convention); the regularized function is entire in the parameters and is never substituted silently.
- **Evaluation.** `evaluate(..., backend="arb")` uses Arb's direct method: certified, but it refuses q+1Fq at |z| ≥ 1 and divergent series (`NoCertifiedMethod`). `hyper_eval` plans a route (transformations, parameter shifts, ODE transport, expansions, unit-argument and Appell routes) and returns a `HyperResult` with its trust; `certified=True` (default) never returns a heuristic value. A divergent series (p > q + 1) has no value unless a summation is stated (`summation="mb"` or `"borel"`).

### 5.11 Trust vocabulary

Results say how far they can be trusted, with the same words everywhere:

| Word | Meaning | Where |
|---|---|---|
| exact | computed by exact arithmetic (L0, canonical rational forms, exact linear algebra); multi-modular steps are accepted when a further prime reproduces them (§5.3) | most symbolic operations |
| certified | proved by exact computation or by a ball that provably contains the value or excludes zero | `equivalent(..., evidence=True)`, `Ball(certified=True)`, `tensor_reduce(..., certify=True)` |
| verified (numerical check) | an exact candidate compared with a certified numerical value at sample points; a disagreement discards it | `integrate` (definite), `lastMethod()` |
| symbolically_certified, numerically_enclosed | an exact value; a ball that provably contains the value | hypergeometric results |
| numerically_crosschecked | independent numerical routes agree, without a proof | hypergeometric results |
| identified (numerical) | found by an integer-relation search and re-checked at higher precision; a candidate, not a proof (`W_IDENTIFIED`) | `integrate`, `relations.identify` |
| heuristic | an estimate without a bound (`W_HEURISTIC`) | mpmath fallbacks, Borel sums, the FP64 fast path before its recheck, browser plots |

### η-functions and multiple zeta values (ETA-1)

- **Heads.** `eta(u, s1, ..., sk)` is a variadic head. It means η_{s₁…s_k}(u) = Σ_{n₁>…>n_k≥0} ∏ⱼ (u + i nⱼ)^(−sⱼ) (working convention C1).
- **Multiple zeta values.** `zeta(s1, ..., sk)` with k ≥ 2 is ζ_{s₁…s_k} = Σ_{n₁>…>n_k≥1} ∏ⱼ nⱼ^(−sⱼ). It is stored as the variadic head `mzv` and printed as `zeta(...)`; in Mathematica syntax it is written `MZV[s1, ..., sk]`.
- **L0 rules.**
  - `eta(u)` = 1 and `zeta(s)` with one argument is the Riemann zeta function.
  - `eta(I, w)` = I^(−|w|) ζ_w, for every word w not starting with 1.
- **Derivatives.** `diff` uses ∂η_w = −Σⱼ sⱼ η_{w+eⱼ}, in both forward and reverse mode.
- **Series.**
  - At a → ∞, an η-word expands asymptotically: the exact Euler–Maclaurin coefficients are computed once per word and cached.
  - At the poles a → −i n, the shift relation is applied first.
  - Elsewhere the series is a Taylor expansion. At a = i m (m ≥ 1) its coefficients are ℚ(i)-combinations of multiple zeta values.
- **Numerics.** `evaluate(..., backend="arb")` evaluates η and MZVs.
  - Depth-1 words use the Hurwitz zeta function (rigorous).
  - Deeper words are shifted to a large argument and summed from the exact asymptotic series, with the last term as the error estimate. This is strong evidence, not a rigorous bound, and the resulting `Ball` has `certified=False`.
  - Multiple zeta values are evaluated by the polylogarithm kernels (certified; see Polylogarithms below).
- **The algebra.** `wolfsymb.eta.EtaAlgebra(u)` provides `canonical`, `shift`, `product`, `diff`, `Sigma`, `large_u`, `small_u`, `summary` and `check_numeric`.
  - **Canonical form.** Every shift is reduced to its class base point Re c + i·frac(Im c) through the shift relation η_w(v) − η_w(v+i) = v^(−s_k) η_{w′}(v+i). Products within a class are linearised by the quasi-shuffle product. Coefficients are canonical rational functions.
  - **Σ.** By default Σ inverts F(u+i) − F(u), as in the weak-coupling QSC package `QSCWeakCoupling2.m`, so Σ[u^(−s)] = −η_s(u). With `convention="C1"` it inverts F(u) − F(u+i) instead. Either way it is computed in closed form: Bernoulli polynomials, η-words for poles and summation by parts. The zero-mode convention is that the purely rational part of the result has no constant term at u = ∞. Poles must lie on the lattice of the word's shift class, and products of words from different classes are not summed.
  - **Divergent words** (first index 1) are formal symbols that obey the shift relation, the derivative and the quasi-shuffle product, with log N dropped, so η_1(u) = i ψ(−iu). Their values at u = i are not provided.
- **Reduction of multiple zeta values.** `zeta_reduce(e, even_basis="pi")` rewrites every MZV in `e`, weight by weight up to weight 18, as a polynomial in the basis.
  - **Relations used:**
    - the double shuffle relations: the stuffle product equals the shuffle product of the iterated-integral words;
    - Hoffman's relation;
    - duality.

    These are row-reduced modulo 62-bit primes, and the rational coefficients come from CRT and rational reconstruction.
  - **Elimination.**
    - Above about 1500 columns, an online sparse echelon form is used. Dual words share one column, and the double shuffle relations are generated lazily, only while the rank is short.
    - After the first prime, the remaining primes run in parallel.
    - Timings: weight 13 about 1 s, 14 about 1.4 s, 15 about 10 s, 16 about 70 s (4 threads).
    - Weights 10 and above are cached on disk once computed, in `$WOLFSYMB_CACHE_DIR` or `~/.cache/wolfsymb`. `WOLFSYMB_NO_CACHE=1` disables the cache. A cached weight loads in about 0.1 s, and the files carry a format version.
  - **Certification.** Every reduction is verified exactly over ℚ against all the independent relations used. These relations are theorems and determine the reduction, so each reduction is proved.
  - **Basis.** It is the MZV Data Mine basis: ζ(2) (written π²/6, or `zeta(2)` with `even_basis="zeta"`), ζ(3), ζ(5), ζ(7), ζ(5,3), ζ(9), ζ(7,3), ζ(11), ζ(5,3,3), ζ(9,3), ζ(6,4,1,1), ζ(13), ζ(7,3,3) and ζ(5,5,3). Higher weights extend it by lowest depth, then odd entries.
  - **Completeness.** The number of basis elements is checked against Zagier's dimension at every weight. Every relation used is a theorem; only completeness rests on the dimension conjecture.
  - **Check.** All 4,095 convergent words through weight 13 agree with the Data Mine tables.
- **Euler sums.** These are alternating sums: a negative index is an alternating slot, for example `mzv(-1)` = −log 2. They are reduced up to weight 8.
  - **Relations.** The double shuffle relations over the alphabet {0, 1, −1} (the stuffle multiplies the signs), Hoffman's relation, the doubling relations Σ_σ ζ(s; σ) = 2^(k−|s|) ζ(s), the generalised (regularised) doubling relations and the regularised double shuffle of Ihara–Kaneko–Zagier.
  - **Dimensions.** The basis sizes follow the Broadhurst–Deligne dimensions F_(w+1) at every weight.
  - **Basis.** It contains the MZV basis and log 2. Its alternating generators are the words found by lowest depth and fewest signs, for example ζ(2, −2) at weight 4. If any alternating sum occurs in an expression, every value in it is written in this basis. Weight 8 takes about 12 s the first time and is then cached.
- **Integer relations** (`wolfsymb.relations`). Three statements are kept apart, and none of them silently becomes `True`:
  - **Candidate.** `find_integer_relation(values, digits, max_coeff, method="lll"|"pslq", gaussian=False)` returns a *candidate*: Σ aᵢxᵢ is consistent with zero when re-checked in ball arithmetic at about 1.5× the precision. LLL runs on FLINT's `fmpz_lll` and handles complex values; PSLQ comes from mpmath. `gaussian=True` allows coefficients in ℤ[i].
  - **Proof.** `prove_relation` proves a relation exactly, through `zeta_reduce` and exact expansion, or reports it "unproved" with the remainder. "Unproved" is not a disproof.
  - **Rejection.** `check_relation` reports "rejected" when the ball excludes zero, which proves the relation false.
  - **Not found.** "not_found" is distinct from "insufficient_precision", which is reported when the precision is below n × (digits of max_coeff). A result that is not found does not prove independence.
  - **Identification.** `identify(x, basis)` returns the candidate expression together with its relation and its proof status.
- **Prototype conventions.** The index order, the step i, the regularisation η_1(u) = i ψ(−iu) and the values at u = i agree with `QSCWeakCoupling2.m`. The package's twisted words η[{z…},{s…}] with z = ±1 are written with negative indices.
- **Check against the prototype.** Random Σ and stuffle cases are run through `QSCWeakCoupling2.m` with `tests/differential/eta_proto`.
  - Every case inside the prototype's domain agrees: 99 identical, and 10 that differ by a constant.
  - The 10 constants come from polynomial × η(u + m i) inputs. The prototype keeps the constant produced by its shift back to the base point, whereas `Sigma` always gives the rational part no constant term at u = ∞, so its result does not depend on how the input is written.
  - Outside the prototype's domain: cases where it leaves Σ unevaluated, and twisted words without the character z^(−iu) its twisted Σ assumes. For the latter its result does not solve the difference equation; ours does, numerically to 10⁻²⁵.
- **Divergent words** also have numerical values and large-u series with log u, through η_1(u) = i ψ(−iu) and the quasi-shuffle decomposition into powers of η_1. For example, η_1 ~ i log u + π/2 + 1/(2u) + …, the prototype's constant.
- **Twisted words.** A negative index gives a twist −1 in that slot: η_w(u) = Σ ∏ⱼ zⱼ^(nⱼ) (u + i nⱼ)^(−|sⱼ|).
  - **Identities.** The shift relation becomes η_w(u) = Z_w η_w(u+i) + Z_{w′} u^(−|s_k|) η_{w′}(u+i), where Z is the product of the twists. The stuffle product adds the indices and multiplies the twists, and the derivative keeps the twist.
  - **Σ.** It uses Euler polynomials when the total twist is −1. The new letter created from a pole carries the twist of the preceding word.
  - **Large-u expansion.** It uses Boole's formula (1 + e^D)^(−1) when the total twist is −1.
  - **Values.** η_w(i) = Z_w i^(−|w|) ζ_w, with ζ_w the alternating (Euler) sum.
  - **Notation.** A depth-1 alternating sum is written `mzv(-s)` (`MZV[-s]` in Mathematica), so that it is not confused with the Riemann value ζ(−s).

### Polylogarithms: MZVs, Euler sums, HPLs and G

- **Heads.**
  - `zeta(s1, ..., sk)` (head `mzv`) accepts signed indices. ζ(s₁…s_k) = Σ_{n₁>…>n_k≥1} ∏ⱼ sign(sⱼ)^{nⱼ} / nⱼ^{|sⱼ|}: a negative index marks an alternating sign in that slot (Euler sums). Mathematica: `MZV[3, -1]`.
  - `hpl(x, m1, ..., mk)` is the harmonic polylogarithm H(m; x) of Remiddi and Vermaseren, in Maitre's conventions. Letters are −1, 0 and 1; a word with an entry |m| > 1 is in m-notation and is stored in a-notation. H(a, w; x) = ∫₀ˣ f_a(t) H(w; t) dt, with f₀ = 1/t, f₁ = 1/(1 − t) and f₋₁ = 1/(1 + t). Mathematica: `HPL[{m1, ..., mk}, x]`.
  - `mpl(y, a1, ..., an)` is Goncharov's G(a; y) = ∫₀ʸ dt/(t − a₁) G(a₂…a_n; t). Mathematica: `G[{a1, ..., an}, y]`.
- **Regularisation and branches.**
  - G(0ⁿ; y) = H(0ⁿ; y) = logⁿ(y)/n!. Trailing zeros are removed by the shuffle product: G(u c 0^m) = Σᵢ G(0ⁱ) (−1)^{m−i} Σ_{v ∈ u ⧢ 0^{m−i}} G(v c).
  - H(a; x) = (−1)^{#(aⱼ = 1)} G(a; x).
  - G is integrated along the straight segment from 0 to y. A letter lying exactly on the segment is passed as for y + i·0. For real x > 1 this is x + i0, the default (`AnalyticContinuationSign = +1`) of Maitre's HPL package. For example, H(1; 3) = −log 2 + iπ and Li₂(3 + i0) has imaginary part +π log 3. The numerical API takes `side=-1` for y − i0.
  - With purely imaginary y and a letter on the segment, the detour passes on the left of the direction of travel.
- **L0 rules.**
  - `hpl(x)` = `mpl(y)` = 1.
  - `hpl(x, 0, ..., 0)` = `mpl(y, 0, ..., 0)` = logⁿ/n!, and H(w; 0) = 0 when w has a nonzero letter.
  - `hpl(x, -1)` = log(1 + x).
  - `hpl(x, 1)` = −log(1 − x). For an exact real x > 1 the result is −log(x − 1) + iπ (x + i0). The symbolic form −log(1 − x) uses the principal logarithm, so on the cut (1, ∞) it is the x − i0 side. Maitre's `HPLConvertToKnownFunctions` has the same caveat.
  - `hpl(1, w)` for convergent words becomes MZVs and Euler sums: H(a; 1) = (−1)^{#(−1)} ζ(s) with σ₁ = b₁ and σⱼ = b_{j−1} bⱼ. Trailing zeros are allowed (log 1 = 0). `hpl(-1, w)` without trailing zeros uses H(a; −1) = (−1)^{#nonzero} H(−a; 1).
  - `mpl` whose letters are all 0 or ±1 becomes ±`hpl`.
  - Depth-one alternating sums `mzv(-s)` stay as heads (`zeta(-s)` is the Riemann value) and evaluate numerically, e.g. ζ(−1) = −log 2.
- **Derivatives.**
  - d/dx H(a, w; x) = f_a(x) H(w; x).
  - G uses the total differential dG(a₁…a_n; a₀) = Σⱼ G(…, âⱼ, …) [dlog(a_{j−1} − aⱼ) − dlog(a_{j+1} − aⱼ)], with a_{n+1} = 0. Terms with a structurally zero difference are dropped; they cancel between equal letters.
  - The indices of `hpl` and `zeta` are constants.
- **Numerics.** `evaluate(..., backend="arb")` and `wolfsymb.polylog` return certified balls (`Ball.certified` is True). Every truncation tail is bounded rigorously. A ball around a truncated sum without such a bound is never labelled certified; the η-word numerics above and the harmonic sums below at non-integer argument are the estimated cases.
  - **Two MZV evaluators** share one interface and one batch structure (tries of suffixes and reflected prefixes).
    - The default `method="auto"` takes the one with the smaller predicted cost for the batch, computed from depth, weight, precision and the trie sizes (`polylog.mzv_method`).
    - Alternating sums always use the Hölder convolution.
    - Measured on an M-series Mac, single positive words: Akhilesh is 1.1–1.5× faster up to ~300 digits, the Hölder convolution 1.2–6× faster from ~1000 digits, and batches favour the Hölder convolution. The predicted choice matched the faster method in every measured case.
    - Tests check the two evaluators against each other on all compositions up to weight 9.
  - **Akhilesh's double tails** (P. Akhilesh, "Double tails of multiple zeta values", Thm. 6 and Thm. 8): ζ(a) = Σ_{M≥1} C(2M, M)^{−1} Σ_{i<k} λ(εᵢ, ε_{i+1}) φ_M(aᵢ) φ_M(bᵢ).
    - Here φ_M(a) is the t^M coefficient of Li_a(t), and λ = 1, 2, 3.
    - The remainder after N terms is 0 ≤ R_N ≤ k(k+1)/2 · N² 4^{−N} π²/6 (Prop. 7 and Thm. 3).
    - The state drops two bits per step, because step-n quantities only enter with weight ≤ 4^{−n}. The fixed-point error is bounded by 2^{−P}(N(6k + 2) + (18k² + 3k) Σₙ 4ⁿ/C(2n, n)).
  - **The Hölder convolution at p = 2** (Borwein, Bradley, Broadhurst and Lisoněk) covers MZVs and Euler sums: G(a; 1) = Σⱼ (−1)ʲ G(1 − aⱼ…1 − a₁; ½) G(a_{j+1}…a_n; ½).
    - Both factors are nested series with |terms| ≤ 2⁻ⁿ.
    - They are summed letter by letter in fixed point (GMP integers scaled by 2^P), in one pass over n for all suffixes of all words in a batch.
    - The fixed-point error is at most 3·depth·N units per sum.
    - All MZVs in one expression are evaluated as one batch, and values are cached per word.
  - **G and HPLs** use Taylor continuation of the vector of suffix values, (t − aⱼ) F′ⱼ = F_{j+1}, along the path.
    - Each step has ratio at most ½. The tail bound is β Σ_{k≥K} q^k, with β = max(1, |F|).
    - A singular endpoint (y equal to a letter) is finished by the series of the reversed word around y (Chen's path splitting).
    - Words with letters 0, ±1 at y = 1 go to the MZV kernel. So do HPLs at x = −1 without trailing zeros, through H(a; −1) = (−1)^{#nonzero} H(−a; 1).
    - The path stays in real arithmetic when it lies on the real axis.
  - **Limitations.**
    - Letters are identified as expressions. Two different expressions with the same value are an ambiguous configuration: the result is indeterminate, and evaluation raises `NumericalPrecisionError` after raising the precision.
    - Divergent words (s₁ = 1, or a first letter equal to the argument) raise `UnsupportedDomainError`.
    - Words are limited to 64 letters.
    - `Ball.radius` is a double: FLINT clamps radii below 2^{−1000} ≈ 10^{−301}, so at more than about 300 digits only the digit strings carry the accuracy.

### Nested harmonic sums

- **Heads.**
  - `sSum(n, a1, ..., ak)` is S(n) = Σ_{n≥i₁≥…≥i_k≥1} ∏ⱼ sign(aⱼ)^{iⱼ} / iⱼ^{|aⱼ|} (nonzero integer indices). Mathematica: `SSum[{a1, ..., ak}, n]`.
  - `sSumEven(n, ...)` and `sSumOdd(n, ...)` are the analytic continuations from the even and from the odd integers. They differ only when an index is negative; otherwise both become `sSum`. Mathematica: `SSumEven`, `SSumOdd`.
  - `zSum(n, b1, ..., bk)` is the sum with strict inequalities and positive indices. Mathematica: `ZSum[{b1, ..., bk}, n]`.
- **L0 rules.** `sSum(n)` = 1. For an integer 0 ≤ n ≤ 2000 the finite sum is a rational number (`sSumEven` at even n and `sSumOdd` at odd n only). `zSum(n, ...)` is 0 for n ≤ 0 as an empty sum, while its series at n ≤ 0 is that of the analytic continuation, which has poles at n < 0.
- **Series, derivatives and limits.** They use the analytic continuation: Laurent series at every integer, powers of 1/n and log n at n → +∞, and derivatives written in nested sums again. `sSum` with a negative index and a symbolic argument raises `UnsupportedDomainError` there: choose the continuation with `sSumEven`/`sSumOdd`, `ssum_continue`, or the `parity` option of `ssum_series` (default even).
- **Numerics.** Values at integers are certified. At other complex n the value comes from the asymptotic expansion after a shift of n, with a truncation error estimated from its last terms: `Ball.certified` is False. Evaluation at a pole raises `UnsupportedDomainError`.
- See `wolfsymb.harmonic_sums`.

### Branch cuts in series and limits

- **The cut.** When the leading coefficient of the argument of `log`, or of a non-integer power, is a negative real number, the argument sits on the branch cut.
- **Choosing the side.** The side from which the argument approaches the cut is read from the first coefficient with a nonzero imaginary part, together with the side of approach (`side=±1` for x ≷ a; limits use both sides).
  - From below, log gives log|a| − iπ, and a^α gets the factor e^(−2πiα) times the principal value.
  - From above, or when every coefficient is real, the principal value is used.
- **Undecidable sides.** If that imaginary part is symbolic, as in `log(-1 - I*g*x)`, the side is undecidable and `series` raises `UnsupportedDomainError`.
- **Limits.** Two-sided limits whose sides differ are `Indeterminate`.
- **Tests.** `tests/property/test_branch_cuts.py` checks random complex-coefficient expansions against direct evaluation on both sides.

## 6. Syntax

WolfSymb has no syntax of its own. Text is **FacetIR** ([github.com/vanbaalon/facet-ir](https://github.com/vanbaalon/facet-ir)). Readers and printers cover its Surface, Strict, Core and Object projections; LaTeX is output only. The mapping:

| WolfSymb | FacetIR |
|---|---|
| sum, product, power | `+`, `*`, `^`; Surface printing uses `-`, `/` and `sqrt` |
| rational p/q | `rat` atom `p/q` (Core and Object), `rat(p, q)` (Strict), `p/q` (Surface) |
| i, π, γ_E, e | `I`, `pi`, `EulerGamma`, `exp(1)` |
| derivative of a user function | `diff[x](f(x, y))` when the arguments are distinct symbols; otherwise Surface prints primes, `f'(x^2)`, and Core and Strict write `fderiv(f, seq{n...}, args...)` |

- Reading applies L0 only. The one exception is `diff[...](...)`, which is evaluated, because a derivative of a general expression has no unevaluated form in the kernel.
- FacetIR heads outside this vocabulary (binders, sets, `rule`, `@`-attributes) and operation heads (`simplify`, `expand`, …) raise `UnsupportedInterchangeError` and are never guessed.
- Parsing declares unknown functions in the target context; `strict=True` makes unknown names errors instead.
- Prefix minus binds below `^` and above `*` (FacetIR §5.2, amended 24 October 2026): `-x^2` is `-(x^2)`, `2^-1` is `1/2`; after an operand `-` and `+` are binary.
- Implicit multiplication (FacetIR §5.5): `2 x`, `2x`, `a b`, `(a + b)(c - d)`, `x sin(y)`; `f(x)` is a call and `f (x)` a product; `a[1]` indexes, `f(x)[1]` indexes the result.
- `e /. x -> v` substitutes (precedence 42, so `a := e /. x -> 1` and `e /. x -> 1 = 0` mean what they say); `e // f` is `f(e)`; `u'(x)`, `u''(x)` are derivatives; `diff[x : 2](f)` is the second derivative; `(x, y) |-> body` is a two-parameter lambda.

**Mathematica syntax** is an option. Use the `"mathematica"` and `"fullform"` projections, `from_mathematica` and `to_mathematica`, or `set_syntax("mathematica")` (or `with syntax("mathematica"):`), which switches display and the default parse dialect. This is presentation only and never part of identity. The reader accepts:
- InputForm and FullForm, with implicit multiplication;
- `f'[x]` primes and `Derivative[...]`;
- `D[e, x]`, `D[e, {x, n}]` and `D[e, x, y]`, which are evaluated;
- Greek named characters, `\[Alpha]` ↔ `alpha`.

Operation heads such as `Expand[...]` are rejected.

### Interchange with SymPy and FORM

- `to_sympy(e)` and `from_sympy(s)` convert numbers, symbols, constants, sums, products and powers, the built-in functions (`Gamma` ↔ `gamma`, `stieltjesGamma` ↔ `stieltjes`, …), user functions, and derivatives (as `Subs(Derivative(…))` at non-symbol arguments).
- `from_sympy` rejects floats. SymPy evaluates on construction, so a round trip can change the form but never the value.
- `to_form(e)` writes a FORM program (`Symbols`, `CFunctions`, `Local F = …;`, `Print;`). `from_form(text)` reads FORM output, mapping `i_` and `pi_` to `I` and `pi`.

## 7. Serialisation

Deterministic CBOR with schema version 1. Nodes are listed in post-order (children before parents), so sharing is preserved. The decoder is bounded by `max_bytes`, validates every field (canonical rationals, UTF-8 text, backward references only), rebuilds through the L0 constructors and never executes code. Malformed input raises `DeserializationError`.

## 8. Errors

Every error derives from `WolfSymbError` and carries a stable code (`E_PARSE`, `E_ARITY`, `E_UNSUPPORTED_DOMAIN`, `E_NOT_ELEMENTARY`, `E_PARAMETER_POLE`, `E_BUDGET_TIME`, …) and a payload, `err.to_dict()`: code, class, message, where (function, argument, file, line, column), hint, did-you-mean suggestions, the error page and data. Messages (warnings) have codes of their own (`W_PRINCIPAL`, `W_IDENTIFIED`, `W_HEURISTIC`, …) and can be silenced or collected (`wolfsymb.messages`). The full list, one page per code, is [errors/index.md](errors/index.md); the guide is [help, errors and messages](help-and-errors.md).

Codes are part of the versioned API.

## 9. Known limitations of v0.1

- Characteristic p: the polynomial layer reduces modulo p (through `modulus=p` or a context of characteristic p), but expression constructors stay exact over ℚ(i).
- Quotient rings with parameters use Buchberger's algorithm over ℚ(i)(parameters); large parametric bases are slow (F4 on the block order generators ≫ parameters is available as engine "f4" but can explode). Confluence checks for indexed families are bounded by a label window.
- Atoms are treated as algebraically independent in canonical rational forms (`together`, `cancel`), so `together(sin(x)^2 + cos(x)^2)` stays as it is. `equivalent` and `simplify` decide trigonometric and exponential identities through exponential forms; identities among other atoms (Γ(x + 1) = x Γ(x)) give `Unknown`, never a wrong `False`.
- Budgets limit term counts, time and result size (`time_limit`, `budget(terms=..., seconds=..., nodes=...)`; a result over `nodes` raises `NodeBudgetExceeded`).
- Browser plots evaluate in float64 and cover elementary functions; special functions are plotted through Arb samples (`viz.sample_plot`) or certified enclosures (`viz.enclosure_plot`).
