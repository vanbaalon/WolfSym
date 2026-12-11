"""Reference sources: polynomials, rational functions, simplification search, linear systems, code generation."""

from build_reference import entry

SETUP = "x, y, z, a, b, t = symbols('x y z a b t')\n"
G = ["polynomials"]

GUIDE = dict(
    name="polynomials",
    title="Polynomials, rational functions, linear systems and code generation",
    summary="""
Exact algebra on polynomials and rational functions with coefficients in Q(i): expansion, the canonical
rational form, factorisation and gcd over Q, over the Gaussian rationals Q(i) and modulo a prime,
partial fractions and collection, structural inspection, a typed polynomial ring, a best-first
simplification search with a pluggable strategy, fast modular evaluation, exact linear systems with
rational-function coefficients, and compiled batch evaluation (C and CUDA). Non-rational atoms
(function calls, radicals, symbolic powers) are treated as independent indeterminates throughout.
""",
    sections=[
        ("Expansion and canonical forms", ["expand", "together", "cancel", "numerator", "denominator", "fraction"]),
        ("Factorisation and gcd (over Q, Q(i) and modulo p)", ["factor", "factor_terms", "gcd_poly", "resultant", "discriminant"]),
        ("Partial fractions and collection", ["apart", "collect"]),
        ("Inspecting structure", ["coeff", "coefficients", "degree", "poly_info", "is_expanded", "is_together", "is_factored",
                                  "is_apart", "is_collected"]),
        ("Polynomial rings", ["polynomial_ring", "PolynomialRing", "PolyElement", "PolyElement.degree",
                              "PolyElement.to_expr"]),
        ("Simplification and search tools (see also docs_external/search_tools.md)",
         ["simplify", "measure", "default_actions", "apply_action", "apply_op", "merge_terms"]),
        ("Modular arithmetic", ["evaluate_mod"]),
        ("Linear systems", ["solve_linear"]),
        ("Polynomial systems", ["groebner_basis", "solve", "Solutions", "ParametricSolutions", "AlgebraicNumber",
                                "AlgebraicFunction", "ideal_dimension"]),
        ("Code generation", ["generate_code", "compile_expressions", "codegen.compile", "CompiledFunction"]),
        ("Kernel entry point", ["run"]),
    ],
    tutorial="""
```python
from wolfsymb import *
x, y, a = symbols("x y a")
expand((x + y)**3)                       # x^3 + 3*x^2*y + 3*x*y^2 + y^3
together(1/x + 1/(x + I))                # canonical form over Q(i): real denominator
factor(x**4 - 1)                         # over Q: (x^2 + 1)*(x - 1)*(x + 1)
factor(x**4 - 1, gaussian=True)          # over Q(i), Mathematica's GaussianIntegers -> True
factor(x**2 + 1, modulus=5)              # over F_5, Mathematica's Modulus -> 5
gcd_poly(x**2 + 1, x**2 + 2*I*x - 1)     # x + I (modular gcd over Q(i))
apart(1/(x**2 - a**2), x)                # partial fractions, a is a coefficient
collect(a*x**2 + x**2 + a*x, x)          # x^2*(a + 1) + a*x
solve_linear([a*x + y - 1, x - a*y], [x, y])     # exact, coefficients in Q(i)(a)
simplify(x/(x + 1) + 1/(x + 1))["value"]          # 1, with a replayable trace
f = compile_expressions([x**2*y + sin(x)], [x, y])  # compiled C, batch evaluation
f([[1.0, 2.0], [0.5, 0.25]])
```
""",
)

# ---------------------------------------------------------------- shared credits

FLINT = ("FLINT, *Fast Library for Number Theory* (W. Hart, F. Johansson, D. Schultz and contributors), "
         "[flintlib.org](https://flintlib.org/doc/)")

POLY_REPR = f"""
- Representation: expressions are converted to FLINT `fmpq_mpoly` polynomials whose generators are the
  symbols and the non-polynomial atoms in canonical order, plus an extra generator I reduced by
  I² = −1, so FLINT's rational kernels do all the work; a Gaussian polynomial costs nothing extra
  when it is real. {FLINT}.
"""

EXPAND_CREDITS = POLY_REPR + """
- Products and powers use FLINT's sparse multivariate arithmetic (`fmpz_mpoly_mul`, which chooses
  between Johnson's heap method and array/dense methods, and `fmpz_mpoly_pow_fps` for powers);
  see [fmpz_mpoly](https://flintlib.org/doc/fmpz_mpoly.html). S. C. Johnson, *Sparse polynomial
  arithmetic*, ACM SIGSAM Bull. 8 (1974), [doi:10.1145/1086837.1086847](https://doi.org/10.1145/1086837.1086847);
  M. Monagan, R. Pearce, *Parallel sparse polynomial multiplication using heaps*, ISSAC 2009,
  [doi:10.1145/1576702.1576735](https://doi.org/10.1145/1576702.1576735).
- FLINT's degree-lexicographic order with the generators in canonical order is WolfSymb's graded
  term order, so the result is built in canonical order without sorting. Sums of at least 64 terms
  are expanded in chunks on `set_threads(n)` worker threads; the output is byte-identical for every
  thread count.
- The output size is estimated (multinomial bound) before allocation, which is how `max_terms` is enforced.
"""

TOGETHER_CREDITS = POLY_REPR + """
- Canonicalisation: the denominator D is made real by multiplying numerator and denominator by its
  conjugate; with the numerator split as A + i·B, gcd(A, B, D) is computed over Q with
  `fmpq_mpoly_gcd` and divided out (a monomial denominator only needs the smallest common
  exponents); D is then made primitive with a positive leading coefficient. FLINT's multivariate gcd
  selects between Brown's dense modular algorithm, Zippel's sparse interpolation and Hensel lifting
  (`fmpz_mpoly_gcd_brown`, `_zippel`, `_zippel2`, `_hensel`); see
  [fmpz_mpoly](https://flintlib.org/doc/fmpz_mpoly.html).
- W. S. Brown, *On Euclid's algorithm and the computation of polynomial greatest common divisors*,
  J. ACM 18 (1971), [doi:10.1145/321662.321664](https://doi.org/10.1145/321662.321664);
  R. Zippel, *Probabilistic algorithms for sparse polynomials*, EUROSAM 1979, LNCS 72,
  [doi:10.1007/3-540-09519-5_73](https://doi.org/10.1007/3-540-09519-5_73).
- Sums of many fractions are combined in a balanced tree; polynomial terms are pushed into one
  polynomial and sorted once (adding one term at a time would be quadratic).
- With `modulus=p`: FLINT `nmod_mpoly` arithmetic and `nmod_mpoly_gcd`, denominator monic in LEX order.
"""

GAUSS_GCD = """
- **Gaussian gcd** (coefficients in Q(i)): a modular algorithm written for WolfSymb. For primes
  p ≡ 1 (mod 4) just below 2⁶² (`n_nextprime`), with r = √−1 mod p, the inputs are mapped to F_p[x…]
  under both embeddings i → r and i → −r and their gcds are computed with FLINT's `nmod_mpoly_gcd`.
  Primes that lose a leading monomial, or whose two images have different supports, are discarded;
  a larger leading monomial marks an unlucky prime. The Gaussian coefficients are recovered as
  re = (c₊ + c₋)/2, im = (c₊ − c₋)/(2r), combined over primes by the Chinese remainder theorem,
  lifted to Q by rational reconstruction (`fmpq_reconstruct_fmpz`) and accepted after exact trial
  division of both inputs. This is the scheme of modular gcds over number fields with rational
  reconstruction and trial division: M. J. Encarnación, *Computing GCDs of polynomials over algebraic
  number fields*, J. Symbolic Comput. 20 (1995), [doi:10.1006/jsco.1995.1052](https://doi.org/10.1006/jsco.1995.1052);
  W. S. Brown (1971), [doi:10.1145/321662.321664](https://doi.org/10.1145/321662.321664).
"""

RATREC = """
- Rational number reconstruction: P. S. Wang, *A p-adic algorithm for univariate partial fractions*,
  SYMSAC 1981, [doi:10.1145/800206.806398](https://doi.org/10.1145/800206.806398); P. S. Wang,
  M. J. T. Guy, J. H. Davenport, *P-adic reconstruction of rational numbers*, ACM SIGSAM Bull. 16
  (1982), [doi:10.1145/1089292.1089293](https://doi.org/10.1145/1089292.1089293). FLINT's
  `fmpq_reconstruct_fmpz` uses the symmetric bounds |n|, d ≤ √(m/2).
"""

FACTOR_CREDITS = POLY_REPR + """
- **Over Q:** FLINT's `fmpq_mpoly_factor` (then `fmpq_mpoly_factor_make_integral`); each factor is
  normalised to content 1 and a positive leading coefficient. A product given as a product is factored one
  given factor at a time (in the variables of the whole expression) and the irreducible factors are merged:
  by uniqueness of the factorisation this is the factorisation of the expanded product, without expanding it. FLINT factors the squarefree parts
  and selects between Wang's EEZ algorithm, Zippel-style sparse lifting and Zassenhaus' method
  (`fmpz_mpoly_factor_wang`, `_zippel`, `_zassenhaus`); see
  [fmpz_mpoly_factor](https://flintlib.org/doc/fmpz_mpoly_factor.html). P. S. Wang, *An improved
  multivariate polynomial factoring algorithm*, Math. Comp. 32 (1978),
  [doi:10.1090/S0025-5718-1978-0568284-3](https://doi.org/10.1090/S0025-5718-1978-0568284-3);
  H. Zassenhaus, *On Hensel factorization I*, J. Number Theory 1 (1969),
  [doi:10.1016/0022-314X(69)90047-X](https://doi.org/10.1016/0022-314X(69)90047-X).
- **Over Q(i):** Trager's norm method. The content in the first variable is factored recursively;
  for the primitive part f, shifts x → x − s·i (s = 0, ±1, ±2, ±3, 5, …) are tried until the norm
  N = f·f̄ (a polynomial over Q) factors into distinct irreducibles N_k over Q (FLINT); each
  factor is h_k = gcd(f, N_k) over Q(i) (Gaussian gcd below), certified irreducible because its norm is
  a constant multiple of N_k, with its multiplicity found by repeated exact division. B. M. Trager,
  *Algebraic factoring and rational function integration*, SYMSAC 1976,
  [doi:10.1145/800205.806338](https://doi.org/10.1145/800205.806338).
""" + GAUSS_GCD + """
- **Modulo p:** FLINT's `nmod_mpoly_factor` (same family of algorithms over F_p);
  see [nmod_mpoly_factor](https://flintlib.org/doc/nmod_mpoly_factor.html).
"""

GCD_CREDITS = POLY_REPR + """
- **Over Q:** FLINT's `fmpq_mpoly_gcd` (monic result), which selects between Brown's dense modular
  algorithm, Zippel's sparse interpolation and Hensel lifting; see
  [fmpz_mpoly](https://flintlib.org/doc/fmpz_mpoly.html). W. S. Brown (1971),
  [doi:10.1145/321662.321664](https://doi.org/10.1145/321662.321664); R. Zippel (1979),
  [doi:10.1007/3-540-09519-5_73](https://doi.org/10.1007/3-540-09519-5_73).
""" + GAUSS_GCD + RATREC + """
- **Modulo p:** FLINT's `nmod_mpoly_gcd`.
"""

APART_CREDITS = """
- Classical algorithm: the denominator (real, integer, from the canonical form) is factored over Q with
  `factor`; the polynomial part is the quotient of numerator by denominator; for each factor qₖ^mₖ the
  numerator R·M⁻¹ mod qₖ^mₖ is computed with the extended Euclidean algorithm (M the product of the
  other factors) and split into qₖ-adic digits, giving the terms aⱼ/qₖ^(mₖ−j). Coefficient arithmetic
  is in Q(i)(other symbols), kept in canonical rational form. See J. von zur Gathen, J. Gerhard,
  *Modern Computer Algebra*, 3rd ed., Cambridge University Press (2013) (partial fractions via the
  extended Euclidean algorithm).
- Rational coefficients and no other symbols: the same algorithm on FLINT's `fmpq_poly`/`fmpz_poly`
  (`fmpz_poly_factor` per given factor of the denominator, `fmpq_poly_xgcd`, `fmpq_poly_divrem`); the
  result is the same expression.
"""

SEARCH_CREDITS = """
- Design (WolfSymb): the kernel executes, checks and records every step; a strategy only proposes and
  ranks moves. Each move is an exact kernel operation, so the result is equal to the input by
  construction (`trust == "exact"`), and a trace replays exactly with `apply_action`. The same search
  is available in C++ (`cpp/tools/simplify.hpp`), so learned policies in `wolf_neural_module/` can
  drive it in-process. See docs_external/search_tools.md.
- Search: best-first over states ordered by cost + estimate, the ordering of A* (P. E. Hart,
  N. J. Nilsson, B. Raphael, *A formal basis for the heuristic determination of minimum cost paths*,
  IEEE Trans. SSC 4 (1968), [doi:10.1109/TSSC.1968.300136](https://doi.org/10.1109/TSSC.1968.300136));
  the estimate need not be admissible, so the result is the best state found, not a proven optimum.
  Ties go to the higher `prior`, then to insertion order (deterministic).
- Default measure: Mathematica's `LeafCount` of the held FullForm (see `leaf_count`).
- Mathematica analogue: `Simplify[e, TransformationFunctions -> ..., ComplexityFunction -> ...]`.
"""

SIMPLIFY_CREDITS = SEARCH_CREDITS + """
- Bounded best-first search over moves with a leaf-count cost and zero-proof acceptance: see J. Carette,
  *Understanding expression simplification*, ISSAC 2004, [doi:10.1145/1005285.1005304](https://doi.org/10.1145/1005285.1005304).
- Saturation move and extraction by cost: M. Willsey et al., *egg: Fast and Extensible Equality Saturation*, POPL 2021,
  [doi:10.1145/3434304](https://doi.org/10.1145/3434304); conditional rewrites with analysis-proved side conditions:
  Y. Zhang et al., *Better Together: Unifying Datalog and Equality Saturation*, PLDI 2023,
  [doi:10.1145/3591239](https://doi.org/10.1145/3591239). A full e-graph is not used; the bounded search was measured to be enough.
- Exact zero tests for the cancellation step: F. Johansson, *Calcium: computing in exact real and complex fields*, ISSAC 2021,
  [doi:10.1145/3452143.3465513](https://doi.org/10.1145/3452143.3465513).
- Trigonometric moves and readable forms: H. Fu, X. Zhong, Z. Zeng, *Automated and readable simplification of trigonometric
  expressions*, Math. Comput. Modelling 44 (2006), [doi:10.1016/j.mcm.2006.01.002](https://doi.org/10.1016/j.mcm.2006.01.002).
- Weight-2 polylogarithm functional equations: L. Lewin, *Polylogarithms and Associated Functions*, North-Holland 1981;
  D. Zagier, *The dilogarithm function*, in Frontiers in Number Theory, Physics and Geometry II, Springer 2007.
- Contiguous (three-term) relations reduced to a two-function basis: DLMF 10.6.1, 10.29.1, 25.11.3, 5.15.1.
"""



GROEBNER_CREDITS = """
- **Lex order on zero-dimensional ideals:** F4 in grevlex, then FGLM modulo each prime (J.-C. Faugère, P. Gianni,
  D. Lazard and T. Mora, *Efficient computation of zero-dimensional Gröbner bases by change of ordering*,
  J. Symbolic Comput. 16 (1993), [doi:10.1006/jsco.1993.1051](https://doi.org/10.1006/jsco.1993.1051)); F4 runs
  directly in lex only for positive-dimensional ideals.
- **F4** (J.-C. Faugère, *A new efficient algorithm for computing Gröbner bases (F4)*, J. Pure Appl. Algebra 139
  (1999), [doi:10.1016/S0022-4049(99)00005-5](https://doi.org/10.1016/S0022-4049(99)00005-5)): pairs of lowest
  lcm degree, symbolic preprocessing, and the reduction of the S-pair rows by the reducer rows modulo a 31-bit
  prime with 64-bit accumulators and delayed reduction, in parallel; the leftover rows are echelonized per
  chunk and merged (the column split of J.-C. Faugère and S. Lachartre, *Parallel Gaussian elimination for
  Gröbner bases computations in finite fields*, PASCO 2010).
- **Pair criteria:** the Gebauer–Möller update (R. Gebauer and H. M. Möller, *On an installation of Buchberger's
  algorithm*, J. Symbolic Comput. 6 (1988)), as UPDATE in T. Becker and V. Weispfenning, *Gröbner Bases*
  (Springer, 1993).
- **Over Q:** the multi-modular method with majority vote on the leading monomials, Chinese remaindering and
  rational reconstruction (E. A. Arnold, *Modular algorithms for computing Gröbner bases*, J. Symbolic Comput.
  35 (2003)); the trace of the first prime is replayed for the others, skipping pair handling, reducer search
  and zero reductions (C. Traverso, *Gröbner trace algorithms*, ISSAC 1988). The result is accepted when a
  further prime reproduces it (probabilistic, as Singular's `modStd` without its final test and msolve).
- **Gaussian coefficients:** primes p ≡ 1 (mod 4) and both embeddings i → ±√−1.
- **Tiny inputs:** a basis with small coefficients is reconstructed from two primes after a learning run of under
  0.3 ms (one prime at a time instead of parallel batches) and checked at two further primes. Lex bases of systems
  with Bézout number ≤ 8 and few terms, and small systems with parameters, are first computed by Buchberger's
  algorithm with the product and chain criteria (B. Buchberger, *Ein Algorithmus zum Auffinden der Basiselemente
  des Restklassenringes nach einem nulldimensionalen Polynomideal*, PhD thesis, Innsbruck 1965) over Q, resp.
  fraction-free over Q(parameters), under a fixed work budget (tens of microseconds); past the budget the methods
  above take over.
- **One parameter:** evaluation and interpolation — the trace is learned at a random value of the parameter and
  replayed at many values and primes; univariate rational reconstruction per coefficient (FireFly/FiniteFlow style:
  J. Klappert and F. Lange, *Reconstructing rational functions with FireFly*, Comput. Phys. Commun. 247 (2020);
  T. Peraro, *FiniteFlow*, JHEP 07 (2019) 031), then CRT and rational reconstruction over Q and an independent check.
  Two or three parameters: the same, recursively (the coefficients of the numerator and of the monic denominator in
  the first parameter reconstructed as rational functions of the next). More parameters use the generic Buchberger
  engine over Q(i)(parameters) (`engine="f4"` runs F4 on the block order generators ≫ parameters, which can be
  much larger).
- " + FLINT + " for the arithmetic modulo p, the primes and the rational reconstruction.
"""

SOLVE_CREDITS = """
- **Rational univariate representation:** F. Rouillier, *Solving zero-dimensional systems through the rational
  univariate representation*, AAECC 9 (1999),
  [doi:10.1007/s002000050114](https://doi.org/10.1007/s002000050114). Coordinates as g(t)/m'(t).
- **Computation modulo primes**, as in msolve (J. Berthomieu, C. Eder and M. Safey El Din, *msolve: a library for
  solving polynomial systems*, ISSAC 2021, [arXiv:2104.03572](https://arxiv.org/abs/2104.03572)): the
  multiplication matrix of the last variable on the standard monomials of the grevlex basis (normal forms by
  F4 matrices), a random projection of the sequence tᵏ (transposed iteration), the minimal polynomial by
  Berlekamp–Massey and the coordinates from the numerators of the generating series (J.-C. Faugère and C. Mou,
  *Sparse FGLM algorithms*, J. Symbolic Comput. 80 (2017); A. Bostan, B. Salvy and É. Schost, *Fast algorithms
  for zero-dimensional polynomial systems using duality*, AAECC 14 (2003)). If the last variable does not
  generate the quotient algebra, a random linear form is adjoined as a new last variable.
- **Exact and numerical solutions:** factorisation over Q with FLINT `fmpz_poly_factor`; certified complex roots
  with `arb_fmpz_poly_complex_roots` and ball evaluation of the coordinates. " + FLINT + "
"""

LINEAR_CREDITS = """
- **Dense square real systems** (numeric, n ≥ 30, at least 20% filled): FLINT's p-adic solver
  `fmpq_mat_solve_fmpz_mat_dixon`. J. D. Dixon, *Exact solution of linear equations using p-adic
  expansions*, Numer. Math. 40 (1982), [doi:10.1007/BF01459082](https://doi.org/10.1007/BF01459082).
- **Sparse square real systems:** WolfSymb's sparse LU modulo a prime (multipliers recorded in elimination
  order) with Dixon's p-adic lifting x = Σ pᵏ xₖ, run until pᵏ exceeds a Hadamard-type bound, then
  rational reconstruction with a common denominator.
- **Other numeric systems** (rectangular, singular, Gaussian): sparse Gauss–Jordan elimination modulo
  primes p ≡ 1 (mod 4) below 2⁶²; when i occurs both embeddings i → ±√−1 are used and the Gaussian parts
  recovered. Pivot sets must agree across primes (a larger rank wins, unlucky primes are discarded);
  values are combined by CRT and rational reconstruction. An inconsistency verdict needs two primes of
  maximal rank that agree.
- **One parameter** (more than 8 equations): evaluation of the parameter at points modulo primes,
  univariate rational function reconstruction (Lagrange interpolation with FLINT's
  `nmod_poly_interpolate_nmod_vec`, then the extended Euclidean algorithm on the interpolation polynomial
  and ∏(t − tⱼ), stopped at half degree), then CRT and rational number reconstruction of the
  coefficients. See J. von zur Gathen, J. Gerhard, *Modern Computer Algebra*, 3rd ed. (2013),
  chapter 5 (rational function reconstruction).
- **Several parameters:** Gauss–Jordan elimination over Q(i)(parameters) with every entry kept in the
  canonical rational form (gcd-reduced, see `together`); the pivot is the shortest remaining row
  (Markowitz-like).
""" + RATREC + """
- **Certification:** every solution is checked exactly before it is returned (integer dot products for real
  numeric systems, exact rational-function arithmetic otherwise).
- Mathematica analogues: `Solve`, `LinearSolve`, `RowReduce`; `Solve[..., Modulus -> p]`.
"""

CODEGEN_CREDITS = """
- Straight-line program over the expressions' shared DAG: hash-consing makes common subexpressions
  identical nodes, and one post-order traversal over all outputs defines each node once (no separate
  CSE pass). Integer powers become binary-powering multiplication chains (D. E. Knuth, *The Art of
  Computer Programming*, vol. 2, §4.6.3), exponents ±½ become `sqrt`. Exact rationals are emitted as
  correctly rounded doubles.
- The Jacobian (`jacobian=True`) is computed symbolically by forward-mode differentiation on the shared
  graph (`jacobian`) and compiled into the same program, so value and derivative code share subexpressions.
- Mathematica analogues: `Compile`, `Experimental`OptimizeExpression`, `CForm`.
"""

FORM_PRED = "Each predicate compares the expression with the canonical result of its operation (L0 structural equality); it is as expensive as the operation."

ENTRIES = [
    # ------------------------------------------------------------ expansion and canonical forms
    entry("expand", [("expand(e)", "distributes products and positive integer powers of sums (over Q(i))."),
                     ("expand(e, max_terms=n)", "raises `ExpansionBudgetExceeded` instead of producing more than n terms."),
                     ("expand(e, modulus=p)", "expands over F_p for a word-size prime p.")],
          details=[
              "Mathematica: `Expand[e]`, `Expand[e, Modulus -> p]`.",
              "Does not descend into function arguments; denominators that are sums stay atoms, so the numerator is "
              "distributed over them (as `Expand` does).",
              "An expression with nothing to distribute is returned unchanged (the same node).",
              "The output size is estimated first; with `max_terms` (or `budget=Budget(terms=n)`) the call raises "
              "`ExpansionBudgetExceeded`, whose `.partial` is the unexpanded input, before allocating. "
              "`budget=Budget(seconds=s)` sets a cooperative time limit.",
              "`modulus=p`: coefficients are reduced to 0 … p−1 (FLINT `nmod_mpoly`); a denominator divisible by p raises "
              "`DivisionByZeroError`, an expression with denominators raises `UnsupportedDomainError` (use `together`). "
              "The imaginary unit is not supported modulo p.",
              "Large sums (≥ 64 terms) are expanded in parallel on `set_threads(n)` threads with byte-identical results.",
              "Expressions with 128 or more atoms (symbols, calls, radicals) are expanded through term streams: each "
              "term stores only its own atoms, so a product over thousands of atoms costs hundreds of bytes per term "
              "instead of kilobytes (a 10⁶-term product over 2,000 atoms: 3.8 s and 334 MB). Below 128 atoms the dense "
              "FLINT kernels are faster. The result is the same either way. For results larger than memory see "
              "`expand_to_file`.",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["expand((x + y)**3)", "expand((x + 1)**2 * (x - 1))"],
              "Scope": ["# Gaussian coefficients:", "expand((x + I)**2)",
                        "# Denominators that are sums stay atoms:", "expand((x + 1)**2 / (x - 1))",
                        "# Function arguments are not expanded:", "expand(sin((x + 1)**2) * (y + 1))"],
              "Options": ["# Over F_3 (Frobenius):", "expand((x + y)**3, modulus=3)",
                          "# raises: a term budget is enforced before allocation\nexpand((x + y)**20, max_terms=10)"],
              "Properties and relations": ["# expand is idempotent and is_expanded tests for its fixed points:",
                                           "e = expand((x + 2*y)**4)\nexpand(e) == e, is_expanded(e)",
                                           "# coeff and degree read the expanded form:",
                                           "coeff((x + y)**5, x**2*y**3), degree((x + y)**5, x)"],
              "Possible issues": ["# raises: modulo p the expression must be a polynomial\nexpand(1/(x + 1), modulus=7)"],
          },
          algorithms=EXPAND_CREDITS,
          related=["together", "factor", "collect", "is_expanded", "coeff", "Budget", "expand_to_file"],
          guides=G),

    entry("expand_to_file", [("expand_to_file(e, path, memory='1GB', format='text')",
                              "expands e into a file, one term per line, holding at most about `memory` of terms in "
                              "memory; returns the counts (terms, runs, spilled_terms, peak_bytes, atoms).")],
          details=[
              "For expansions larger than memory (FORM's sort files). Terms are collected in a hash table; past the "
              "limit they are sorted and written to a run file next to `path` (or in `spill_dir`), and the runs are "
              "merged, equal monomials added, into the output. The run files are removed afterwards.",
              "`format`: `\"text\"` (FacetIR surface) or `\"mathematica\"` (InputForm). The lines are in the stream's "
              "monomial order, not canonical order; `load_terms(path)` reads them back as one expression.",
              "The last multiplication of `e` (or each term of a top-level sum) is the streamed one; its factors are "
              "expanded in memory first. The limit counts term storage; the process uses somewhat more (10⁷ terms "
              "with a 256 MB limit: 25 s, 574 MB peak, a 330 MB file).",
          ],
          setup=SETUP + "import tempfile, os\npath = os.path.join(tempfile.mkdtemp(), 'terms.txt')\n",
          examples={"Basic examples": ["r = expand_to_file((x + y + 1)**12 * (x - y), path, memory='1KB')\nr['terms'], r['runs']",
                                       "load_terms(path) == expand((x + y + 1)**12 * (x - y))"]},
          related=["expand", "load_terms", "terms"],
          guides=G),

    entry("load_terms", [("load_terms(path, format='text')", "the sum of the terms in a file written by "
                                                              "`expand_to_file`, parsed and added in chunks.")],
          setup=SETUP + "import tempfile, os\npath = os.path.join(tempfile.mkdtemp(), 'terms.txt')\n",
          examples={"Basic examples": ["expand_to_file((a + b)**4, path)['terms']", "load_terms(path)"]},
          related=["expand_to_file", "expand"],
          guides=G),

    entry("together", [("together(e)", "the canonical rational form: one fraction, numerator and denominator coprime over Q(i)."),
                       ("together(e, modulus=p)", "the canonical form over F_p (monic denominator).")],
          details=[
              "Mathematica: `Together[e]` (and `Cancel[e]`: both give the same form here).",
              "Non-rational atoms (calls, radicals, symbolic powers) are independent indeterminates.",
              "The form is (A + i·B)/D with A, B, D polynomials over Q, gcd(A, B, D) = 1, and D real, primitive, with "
              "integer coefficients and a positive leading coefficient. It is unique: two rational functions are "
              "equal exactly when their canonical forms are identical.",
              "When D = 1 the numerator keeps its rational coefficients (`x/2 + y/3` is already canonical); use "
              "`fraction` for an integer numerator.",
              "`modulus=p`: over F_p with FLINT `nmod_mpoly`; the denominator is monic; a denominator divisible by p raises "
              "`DivisionByZeroError`; I is not supported.",
              "`budget=Budget(seconds=s)` sets a cooperative time limit.",
          ],
          definition=r"For $f = P/Q$ with $P, Q \in \mathbb{Q}(i)[x_1,\ldots]$: $\operatorname{together}(f) = (A + iB)/D$ with $A, B, D \in \mathbb{Q}[x_1,\ldots]$, $\gcd(A,B,D)=1$, $D$ primitive in $\mathbb{Z}[x_1,\ldots]$ with positive leading coefficient.",
          setup=SETUP,
          examples={
              "Basic examples": ["together(1/x + 1/y)", "together((x**2 - 1)/(x - 1))"],
              "Scope": ["# The denominator is made real:", "together(1/(x + I))",
                        "# Atoms are indeterminates:", "together(sin(x)/x + 1/(x*sin(x)))",
                        "# Radicals are reduced by L0 first:", "together(sqrt(2)/x + 1/(sqrt(2)*x))"],
              "Options": ["together(x/2 + 1, modulus=7)", "together(1/x + 1/y, modulus=7)"],
              "Properties and relations": ["# cancel is the same operation:", "together(1/(x + I) + 1/(x - I)) == cancel(1/(x + I) + 1/(x - I))",
                                           "# numerator and denominator of the canonical form with integer coefficients:",
                                           "fraction(x/2 + 1/y)"],
              "Possible issues": ["# Identities between atoms are not used (sin^2 + cos^2 stays):",
                                  "together(sin(x)**2 + cos(x)**2 - 1)",
                                  "# raises: the denominator 3 vanishes modulo 3\ntogether(x/3, modulus=3)"],
          },
          algorithms=TOGETHER_CREDITS,
          related=["cancel", "fraction", "numerator", "denominator", "factor", "apart", "equivalent", "is_together"],
          guides=G),

    entry("cancel", [("cancel(e)", "the same canonical rational form as `together(e)`."),
                     ("cancel(e, modulus=p)", "over F_p.")],
          details=["Mathematica: `Cancel[e]`. In WolfSymb `cancel` and `together` are one operation: the canonical form is "
                   "already a single fraction with coprime numerator and denominator.",
                   "Both names exist for familiarity and as separate moves in the simplification search."],
          setup=SETUP,
          examples={"Basic examples": ["cancel((x**2 - 1)/(x - 1))", "cancel((x**2 + 2*I*x - 1)/(x + I))"],
                    "Properties and relations": ["e = 1/x + 1/(x + 1)\ncancel(e) == together(e)"]},
          algorithms=TOGETHER_CREDITS,
          related=["together", "fraction", "factor"], guides=G),

    entry("numerator", [("numerator(e)", "the numerator of the canonical rational form, with integer coefficients.")],
          details=["Mathematica: `Numerator[Together[e]]` (up to the placement of the rational content).",
                   "Equals `fraction(e)[0]`: the rational content of the numerator is moved into the denominator so that both "
                   "have integer coefficients. The numerator may have Gaussian coefficients; the denominator is real."],
          setup=SETUP,
          examples={"Basic examples": ["numerator(x/2 + 1/y)", "numerator(1/(x + I))"],
                    "Properties and relations": ["e = x/3 + 1/(2*y)\nnumerator(e) / denominator(e) == together(e)"]},
          algorithms=TOGETHER_CREDITS,
          related=["denominator", "fraction", "together"], guides=G),

    entry("denominator", [("denominator(e)", "the denominator of the canonical rational form: real, integer coefficients, positive leading coefficient.")],
          details=["Mathematica: `Denominator[Together[e]]`.", "Equals `fraction(e)[1]`."],
          setup=SETUP,
          examples={"Basic examples": ["denominator(x/2 + 1/y)", "denominator(1/(x + I))"],
                    "Scope": ["denominator(x**2 + 1)"]},
          algorithms=TOGETHER_CREDITS,
          related=["numerator", "fraction", "together"], guides=G),

    entry("fraction", [("fraction(e)", "the pair (numerator, denominator) of the canonical rational form, both with integer coefficients.")],
          details=["Mathematica: `NumeratorDenominator[Together[e]]`.",
                   "The numerator's rational content p/q is moved out: N/D = (p·N′)/(q·D), so `fraction(x/2) == (x, 2)`.",
                   "Gaussian numerators keep a common integer content over their real and imaginary parts."],
          setup=SETUP,
          examples={"Basic examples": ["fraction(x/2 + 1/y)", "fraction(x/2)"],
                    "Scope": ["fraction(I*x/2 + 1/(3*y))", "fraction(1/(x + I))"]},
          algorithms=TOGETHER_CREDITS,
          related=["numerator", "denominator", "together"], guides=G),

    # ------------------------------------------------------------ factorisation and gcd
    entry("factor", [("factor(e)", "factorisation over Q (over Q(i) when a coefficient is non-real); rational functions factor numerator and denominator."),
                     ("factor(e, gaussian=True)", "factorisation over the Gaussian rationals Q(i), like Mathematica's `Factor[e, GaussianIntegers -> True]`."),
                     ("factor(e, modulus=p)", "factorisation over F_p, like `Factor[e, Modulus -> p]`.")],
          details=[
              "Mathematica: `Factor[e]`, `Factor[e, GaussianIntegers -> True]`, `Factor[e, Modulus -> p]`.",
              "The input is first put in canonical rational form; non-rational atoms are indeterminates (`sin(x)^2 − 1` factors).",
              "Over Q: integer factors with content 1 and a positive leading coefficient, times a rational constant.",
              "Over Q(i): monic irreducible factors times a Gaussian constant (the leading coefficient), e.g. "
              "`x^2 + 1 → (x − I)(x + I)`. Each factor is certified irreducible by its norm. With non-real coefficients "
              "and `gaussian=False`, the (real) denominator is factored over Q.",
              "Only Q(i) is available as an extension: `x^2 − 2` is irreducible.",
              "`modulus=p`: word-size prime p; coefficients in 0 … p−1; I is not supported.",
              "`budget=Budget(seconds=s)` sets a cooperative time limit; one large FLINT factorisation is not interrupted.",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["factor(x**4 - 1)", "factor(6*x**2 - 6)", "factor(x**4 + 4)"],
              "Scope": ["# Multivariate, with multiplicities:", "factor(x**2*y**2 + 2*x*y**2 + y**2 - x**2 - 2*x - 1)",
                        "# Rational functions:", "factor((x**2 - y**2)/(x**3 - 1))",
                        "# Non-real coefficients switch to Q(i):", "factor(x**2 + 2*I*x - 1)",
                        "# Atoms are indeterminates:", "factor(sin(x)**2 - 1)"],
              "Options": ["factor(x**4 - 1, gaussian=True)", "factor(x**2 + y**2, gaussian=True)",
                          "factor(4*x**2 + 4, gaussian=True)", "factor(x**2 + 1, modulus=5)",
                          "factor(x**4 + 1, extension=parse('sqrt(2)'))"],
              "Properties and relations": ["# expand undoes factor:", "e = (x**3 - y**3)*(x + 2)\nexpand(factor(e)) == expand(e)",
                                           "# is_factored tests for the fixed points:", "is_factored(factor(x**6 - 1))"],
              "Possible issues": ["# Irreducible over Q and over Q(i) (roots ±(1 − i)/√2 are not Gaussian):", "factor(x**2 + I)",
                                  "factor(x**2 - 2)",
                                  "# raises: the modulus must be prime\nfactor(x**2 + 1, modulus=4)"],
          },
          algorithms=FACTOR_CREDITS,
          related=["factor_terms", "gcd_poly", "together", "expand", "apart", "is_factored"],
          guides=G),

    entry("factor_terms", [("factor_terms(e)", "pulls the rational content and the common monomial out of a sum: 6x² + 4x → 2x(3x + 2).")],
          details=["Mathematica: `FactorTerms` combined with pulling out common powers (no polynomial factorisation).",
                   "The content is taken over all real and imaginary parts of the coefficients; the common monomial uses the "
                   "smallest numeric exponent of each base present in every term (bases may be atoms, exponents may be negative or fractional).",
                   "The sign is chosen so that the leading term's coefficient becomes positive.",
                   "Products and powers are processed factor by factor; anything else is returned unchanged.",
                   "Because of ADR-003 a numeric multiple of a sum inside a larger sum is flattened back; see `merge_terms`."],
          setup=SETUP,
          examples={"Basic examples": ["factor_terms(6*x**2 + 4*x)", "factor_terms(-6*x**2*y + 4*x*y)"],
                    "Scope": ["factor_terms(x/2 + x*y/3)", "factor_terms(sin(a)**2*x + sin(a)**3)",
                              "factor_terms(x**Fraction(3, 2) + x**Fraction(1, 2))"],
                    "Properties and relations": ["# factor also factors the remaining polynomial:",
                                                 "factor_terms(2*x**3 - 2*x), factor(2*x**3 - 2*x)"]},
          related=["factor", "collect", "merge_terms"], guides=G),

    entry("resultant", [("resultant(f, g, x)", "the resultant of two polynomials with respect to x.")],
          details=["Mathematica: `Resultant[f, g, x]`.", "Rational coefficients; other symbols are kept (FLINT `fmpq_mpoly_resultant`).",
                   "It vanishes exactly where f and g, as polynomials in x, have a common root (or both leading coefficients vanish)."],
          setup=SETUP,
          examples={"Basic examples": ["resultant(x**2 - a, x - b, x)", "resultant(x**2 + y**2 - 1, x - y, x)"]},
          related=["discriminant", "gcd_poly", "solve"], guides=G),

    entry("discriminant", [("discriminant(f, x)", "the discriminant of a polynomial with respect to x.")],
          details=["Mathematica: `Discriminant[f, x]`.", "Rational coefficients; zero exactly where f has a repeated root in x."],
          setup=SETUP,
          examples={"Basic examples": ["discriminant(a*x**2 + b*x + 1, x)", "discriminant(x**3 - a*x + b, x)"]},
          related=["resultant", "solve"], guides=G),

    entry("gcd_poly", [("gcd_poly(f, g)", "the monic greatest common divisor of two polynomials over Q, or over Q(i) when a coefficient is non-real."),
                       ("gcd_poly(f, g, modulus=p)", "the gcd over F_p.")],
          details=["Mathematica: `PolynomialGCD[f, g]` (Mathematica keeps the integer content; WolfSymb's gcd over a field is monic).",
                   "Monic with respect to the leading term in LEX order of the generators in canonical order.",
                   "Atoms (calls, radicals) are allowed as generators; arguments must be polynomials, else `UnsupportedDomainError`.",
                   "Multivariate inputs are supported."],
          setup=SETUP,
          examples={"Basic examples": ["gcd_poly(x**2 - 1, x**2 + 2*x + 1)", "gcd_poly(x**2*y - y, x*y + y)"],
                    "Scope": ["# Over Q(i) (modular algorithm):", "gcd_poly(x**2 + 1, x**2 + 2*I*x - 1)",
                              "gcd_poly(expand((x + I*y)**2*(x - y)), expand((x + I*y)*(x + y)))"],
                    "Options": ["gcd_poly(x**2 - 1, x**2 - 3*x + 2, modulus=5)"],
                    "Properties and relations": ["# The gcd divides both arguments:",
                                                 "f, g = expand((x + 1)**2*(x - 2)), expand((x + 1)*(x + 3))\nh = gcd_poly(f, g)\ntogether(f/h), together(g/h)"],
                    "Possible issues": ["# The content is not part of a gcd over a field:", "gcd_poly(6*x, 4*x)",
                                        "# raises: arguments must be polynomials\ngcd_poly(1/x, x)"]},
          algorithms=GCD_CREDITS,
          related=["factor", "together", "cancel"], guides=G),

    # ------------------------------------------------------------ partial fractions and collection
    entry("apart", [("apart(e, v)", "the partial-fraction decomposition of e in the variable v over Q; other symbols are coefficients.")],
          details=["Mathematica: `Apart[e, v]`.",
                   "The denominator is factored over Q; irreducible factors of higher degree (such as x² + 1) stay as they are. "
                   "Factors free of v are constants.",
                   "Factors are normalised to a positive leading coefficient in v; numerators have their rational content pulled "
                   "out (as Mathematica writes them). The polynomial part comes first.",
                   "If the denominator does not depend on v the result is `expand(e)`.",
                   "Coefficients may be rational functions of other symbols and Gaussian numbers.",
                   "`budget=Budget(seconds=s)` sets a cooperative time limit."],
          definition=r"For $N/D$ with $D = c\prod_k q_k^{m_k}$ over $\mathbb{Q}$: $\dfrac{N}{D} = P + \sum_k \sum_{j=1}^{m_k} \dfrac{a_{kj}}{q_k^{\,j}}$ with $\deg_v a_{kj} < \deg_v q_k$.",
          setup=SETUP,
          examples={"Basic examples": ["apart(1/(x**2 - 1), x)", "apart((x**3 + 1)/(x**2*(x + 1)**2), x)"],
                    "Scope": ["# Parameters are coefficients:", "apart(1/((x - a)*(x - b)), x)", "apart(1/(x**2 - a**2), x)",
                              "# Atoms as coefficients:", "apart(sin(y)/(x*(x + 1)), x)",
                              "# Polynomial part:", "apart(x**3/(x**2 + 1), x)"],
                    "Properties and relations": ["# together undoes apart:", "e = (x**2 + 3)/((x - 1)**2*(x + 2))\ntogether(apart(e, x)) == together(e)",
                                                 "is_apart(apart(e, x), x)"],
                    "Possible issues": ["# Only factors over Q are split (no splitting over Q(i)):", "apart(1/(x**2 + 1), x)",
                                        "# A numerator of lower degree over a power of an irreducible quadratic is already a single term:",
                                        "apart((2*x + 3)/(x**2 + x + 1)**2, x)"]},
          algorithms=APART_CREDITS,
          related=["together", "factor", "collect", "is_apart"], guides=G),

    entry("collect", [("collect(e, v)", "groups the expanded expression by powers of v, like Mathematica's `Collect[e, v]`."),
                      ("collect(e, [v1, v2, ...])", "collects nested in the order of the variables."),
                      ("collect(e, vars, coeff_transform=op)", "applies an operation to every coefficient.")],
          details=["Mathematica: `Collect[e, {v1, v2}]`, `Collect[e, v, h]` (here h is named: `\"together\"`, `\"cancel\"`, "
                   "`\"factor\"`, `\"expand\"` or `\"factor_terms\"`).",
                   "The expression is expanded first; `v` may be any atom (e.g. `sin(x)`), matched as a base with any exponent.",
                   "Groups are ordered by exponent; a missing transform leaves coefficients as sums.",
                   "`budget=Budget(seconds=s)` sets a cooperative time limit."],
          setup=SETUP,
          examples={"Basic examples": ["collect(a*x**2 + b*x**2 + a*x + x*y, x)", "collect(expand((1 + a*x + b*y)**2), [x, y])"],
                    "Scope": ["collect(a*sin(x) + b*sin(x) + a, sin(x))", "collect(a*x*y + b*x*y + a*x + b*y, [x, y])"],
                    "Options": ["collect((1/(1 + a) + 1/(1 - a))*x + x**2, x, coeff_transform='together')",
                                "collect(a**2*x**2 - x**2 + a*x, x, coeff_transform='factor')"],
                    "Properties and relations": ["e = collect(expand((x + a)**3), x)\nexpand(e) == expand((x + a)**3), is_collected(e, x)"],
                    "Possible issues": ["# raises: coeff_transform must be a named operation\ncollect(x*a, x, coeff_transform='simplify')"]},
          related=["coeff", "expand", "apart", "factor_terms", "is_collected"], guides=G),

    # ------------------------------------------------------------ structure
    entry("coeff", [("coeff(e, m)", "the coefficient of the monomial m (coefficient 1) in the expanded form of e."),
                    ("coeff(e, v, n)", "the coefficient of v^n for a generator v; n may be 0 or negative.")],
          details=["Mathematica: `Coefficient[e, m]` and `Coefficient[e, v, n]`.",
                   "A term matches when every base of m occurs in it with exactly the same exponent; the other factors of the term "
                   "form the coefficient. Bases may be atoms (`sin(x)`, `1/(x + 1)`).",
                   "The monomial must have coefficient 1, else `UnsupportedDomainError`.",
                   "`coeff(e, v, n)` is `coefficients(e, v).get(n, 0)`: e must be a Laurent polynomial in v."],
          setup=SETUP,
          examples={"Basic examples": ["coeff((x + y)**3, x**2*y)", "coeff((x + y)**3, x**2)"],
                    "Scope": ["coeff(x*y + x + x**2, x)", "coeff(a*sin(x)**2 + b*sin(x), sin(x)**2)", "coeff(x/(x + 1), x)",
                              "# The term of degree 0 and a negative power:", "coeff(expand((x + a + 1/x)**2), x, 0)",
                              "coeff(expand((x + a + 1/x)**2), x, -1)"],
                    "Possible issues": ["# The monomial 1 matches every term, so it does not give the constant term:", "coeff(x**2 + 3, 1)",
                                        "# Use coeff(e, x, 0) for the term of degree 0 in x:", "coeff(x**2 + 3, x, 0)",
                                        "# raises: the monomial must have coefficient 1\ncoeff(x**2 + 3*x, 2*x)"]},
          related=["coefficients", "degree", "collect", "expand", "poly_info"], guides=G),

    entry("coefficients", [("coefficients(e, v)", "{n: coefficient of v^n} of a Laurent polynomial in v."),
                           ("coefficients(e, [v1, v2, ...])", "{(n1, n2, ...): coefficient} for several generators.")],
          details=["Mathematica: `CoefficientRules[e, {v1, v2, ...}]`, and `CoefficientList` when the exponents are shifted to start at 0.",
                   "The expression is expanded first. Generators are symbols or atoms such as `log(u)`; everything free of them "
                   "(other symbols, constants, atoms) goes into the coefficients.",
                   "Exponents are integers and may be negative; zero coefficients are omitted, so `coefficients(0, v)` is `{}`.",
                   "A generator inside another atom, under a non-integer power, or in a denominator that is not a monomial raises "
                   "`UnsupportedDomainError`.",
                   "Typical use: the terms of a series by powers of the variable and of its logarithm, "
                   "`coefficients(s.truncate(), [x, log(x)])`."],
          definition=r"For $e = \sum_{n \in \mathbb{Z}^k} c_n\, v_1^{n_1} \cdots v_k^{n_k}$ with $c_n$ free of the $v_j$: $\operatorname{coefficients}(e, [v_1,\ldots,v_k]) = \{n \mapsto c_n : c_n \neq 0\}$.",
          setup=SETUP,
          examples={"Basic examples": ["coefficients(expand((x + a + 1/x)**2), x)", "coefficients(expand((x + y + 1)**2), [x, y])"],
                    "Scope": ["# Powers of a logarithm as a second generator:",
                              "coefficients(expand((1 + log(x))**2/x**2 + a*log(x)), [x, log(x)])",
                              "coefficients(0, x)"],
                    "Possible issues": ["# raises: not a Laurent polynomial in x\ncoefficients(1/(x + 1), x)",
                                        "# Apart first to get the polynomial part and the poles:", "apart(x**2/(x + 1), x)"]},
          related=["coeff", "degree", "collect", "series", "apart"], guides=G),

    entry("degree", [("degree(e, v)", "the degree of e in the symbol v (−1 for 0).")],
          details=["Mathematica: `Exponent[e, v]` (which gives −∞ for 0).",
                   "The expression is expanded first. Other symbols and atoms free of v are coefficients.",
                   "A negative or non-integer power of v, or v inside an atom, raises `UnsupportedDomainError`."],
          setup=SETUP,
          examples={"Basic examples": ["degree((x + 1)**5 + y, x)", "degree(x**2*y**3, y)"],
                    "Scope": ["degree(sin(y)*x**3, x)", "degree(0, x)"],
                    "Possible issues": ["# raises: not a polynomial in x\ndegree(x**2*sin(x), x)",
                                        "# For negative powers, the exponents of coefficients(e, x):", "max(coefficients(x**2 + 1/x, x))"]},
          related=["coeff", "coefficients", "poly_info", "PolyElement.degree"], guides=G),

    entry("poly_info", [("poly_info(e)", "degree per variable, total degree, term count, coefficient height and content of a polynomial."),
                        ("poly_info(e, vars)", "the same with respect to the given variables (other symbols are coefficients).")],
          details=["Returns a dict with `vars`, `degrees`, `total_degree`, `term_count`, `coefficient_bits` (largest numeric coefficient, "
                   "bits of numerator and denominator), `content` (rational gcd of the numeric coefficients) and "
                   "`numeric_coefficients` (False when factors other than the variables occur).",
                   "Without `vars`, the free symbols are used. The input is expanded first (an expanded input is not copied).",
                   "A negative or non-integer power of a variable raises `UnsupportedDomainError`.",
                   "Intended as a cheap feature vector for search strategies (docs_external/search_tools.md)."],
          setup=SETUP,
          examples={"Basic examples": ["poly_info((x + 2*y)**3)"],
                    "Scope": ["poly_info(a*x**2 + 3, [x])", "poly_info(6*x**2 + 4*x)"]},
          related=["degree", "coeff", "stats", "measure"], guides=G),

    entry("is_expanded", [("is_expanded(e)", "True when `expand(e)` is e.")],
          details=[FORM_PRED],
          setup=SETUP,
          examples={"Basic examples": ["is_expanded(x**2 + 2*x + 1), is_expanded((x + 1)**2)"]},
          related=["expand", "is_together", "is_factored"], guides=G),

    entry("is_together", [("is_together(e)", "True when e is in canonical rational form.")],
          details=[FORM_PRED],
          setup=SETUP,
          examples={"Basic examples": ["is_together(1/x + 1/y), is_together(together(1/x + 1/y))"]},
          related=["together", "is_expanded"], guides=G),

    entry("is_factored", [("is_factored(e)", "True when `factor(e)` is e.")],
          details=[FORM_PRED],
          setup=SETUP,
          examples={"Basic examples": ["is_factored((x + 1)**2), is_factored(x**2 - 1)", "is_factored(6*(x - 1)*(x + 1))"]},
          related=["factor", "is_expanded"], guides=G),

    entry("is_apart", [("is_apart(e, v)", "True when `apart(e, v)` is e.")],
          details=[FORM_PRED],
          setup=SETUP,
          examples={"Basic examples": ["e = 1/(x**2 - 1)\nis_apart(e, x), is_apart(apart(e, x), x)"]},
          related=["apart", "is_together"], guides=G),

    entry("is_collected", [("is_collected(e, vars)", "True when `collect(e, vars)` is e.")],
          details=[FORM_PRED],
          setup=SETUP,
          examples={"Basic examples": ["is_collected(a*x + b*x, x), is_collected(collect(a*x + b*x, x), x)"]},
          related=["collect", "is_apart"], guides=G),

    # ------------------------------------------------------------ polynomial rings
    entry("polynomial_ring", [("R, (u, v) = polynomial_ring(\"u v\")", "a polynomial ring over Q with named generators, and its generators.")],
          details=["Names are separated by spaces or commas. Same as `PolynomialRing(names)` followed by `R.gens`.",
                   "Options `coefficients=\"QQ\"` (the only supported domain), `order` (recorded, see `PolynomialRing`) and `context`."],
          examples={"Basic examples": ["R, (u, v) = polynomial_ring('u v')\n(u + v)**2", "R, (p, q) = polynomial_ring('p, q')\nR"]},
          related=["PolynomialRing", "PolyElement"], guides=G),

    entry("PolynomialRing", [("PolynomialRing(names)", "the typed domain Q[names]: calling it on a value gives a `PolyElement`."),
                             ("PolynomialRing(names, coefficients=\"QQ\", order=\"grevlex\", context=None)", "with explicit options.")],
          details=["Attributes: `symbols` (the generator symbols), `gens` (the generators as elements), `coefficients`, `order`, `context`.",
                   "`R(value)` expands the value and checks that it is a polynomial in the generators with rational coefficients; "
                   "otherwise `UnsupportedDomainError`.",
                   "Only `coefficients=\"QQ\"` is accepted. `order` is stored but does not change the printed or stored order: elements "
                   "are kept in WolfSymb's canonical (graded) term order.",
                   "Mathematica has no typed ring; the closest is working with `PolynomialQ`-checked expressions."],
          examples={"Basic examples": ["R = PolynomialRing(['u', 'v'])\nu, v = R.gens\nR(u.to_expr()**2 - 1)"],
                    "Scope": ["R = PolynomialRing(['u', 'v'])\nR.symbols, R.order"],
                    "Possible issues": ["# raises: only rational coefficients\nPolynomialRing(['u'], coefficients='ZZ')",
                                        "# raises: not a polynomial\nR = PolynomialRing(['u'])\nR(1/R.symbols[0])"]},
          related=["polynomial_ring", "PolyElement"], guides=G),

    entry("PolyElement", [("PolyElement", "an element of a `PolynomialRing`: an expanded polynomial with ring-checked arithmetic.")],
          details=["Supports `+`, `-`, `*` with elements of the same ring, Python ints and `Fraction`s, `**` with a non-negative "
                   "integer exponent, unary `-`, `==`, hashing and `len` (number of terms). Elements are native FLINT "
                   "`fmpq_mpoly` polynomials: arithmetic never builds expressions, and `to_expr()` converts on request "
                   "(cached).",
                   "Elements of different rings do not mix (`UnsupportedDomainError`); mixing with a plain `Expr` is a `TypeError` "
                   "(convert with `R(expr)` or `p.to_expr()`).",
                   "Attributes: `ring`, `expr`. There is no division; use `together`/`gcd_poly`/`factor` on `p.to_expr()`."],
          setup="R, (u, v) = polynomial_ring('u v')\n",
          examples={"Basic examples": ["(u + v)**2 - 2*u*v", "Fraction(1, 2)*u - 3"],
                    "Properties and relations": ["(u + v) == R(u.to_expr() + v.to_expr())",
                                                 "factor(((u + v)**3).to_expr())"],
                    "Possible issues": ["# raises: different rings\nS, (w,) = polynomial_ring('w')\nu + w",
                                        "# raises: negative powers leave the ring\nu**-1"]},
          related=["PolynomialRing", "PolyElement.degree", "PolyElement.to_expr"], guides=G),

    entry("PolyElement.degree", [("p.degree(g)", "the degree of p in the generator g (an element or a symbol); −1 for 0."),
                                 ("p.degree()", "the total degree; −1 for 0.")],
          details=["Same as `degree(p.to_expr(), g)`, read from the native polynomial."],
          setup="R, (u, v) = polynomial_ring('u v')\n",
          examples={"Basic examples": ["((u + v)**3 * v).degree(u), ((u + v)**3 * v).degree(v), ((u + v)**3 * v).degree()"]},
          related=["degree", "PolyElement"], guides=G),

    entry("PolyElement.to_expr", [("p.to_expr()", "the underlying expression (expanded), for use with every other WolfSymb function.")],
          details=["A `PolyElement` is a native polynomial of its ring; `to_expr()` converts it to an ordinary expanded "
                   "`Expr` (the inverse is `R(expr)`).",
                   "Arithmetic between elements stays native and fast; convert only to call functions that take "
                   "expressions (factor, series, substitute, ...)."],
          setup="R, (u, v) = polynomial_ring('u v')\n",
          examples={"Basic examples": ["p = (u - v)*(u + v)\np.to_expr(), factor(p.to_expr())"]},
          related=["PolyElement", "PolynomialRing"], guides=G),

    # ------------------------------------------------------------ simplification search
    entry("simplify", [("simplify(e)", "the simplest equal form found by a deterministic best-first search over exact moves at any subexpression."),
                       ("simplify(e, assumptions=conditions, report=True)", "scoped refinement and search with residual assumptions and required domain predicates."),
                       ("simplify(e, report=True)", "the search report: value, trace, status, trust and the side conditions the result assumes."),
                       ("simplify(e, propose=f, estimate=h)", "uses a strategy: `f(state)` proposes moves, `h(state)` is added to the cost when ordering the frontier.")],
          details=["Moves: expand, together, cancel, factor, factor_terms, apart, collect, pairwise merges of terms, the "
                   "assumption-guarded rules (`sqrt` and `log` of quantities known positive or negative from the symbols' "
                   "declarations, exp(log z) = z, log(exp z) = z for real z) and the Pythagorean rewrites "
                   "(sin² + cos² = 1, cosh² − sinh² = 1).",
                   "Exact values first (`trig.exact_values`, the simplify level of the L0 rules): sin, cos, tan, sec, csc, "
                   "cot at rational multiples of π with denominators 5, 8, 10, 12 (nested radicals; 1, 2, 3, 4, 6 are "
                   "folded when built), asin, acos, atan at those values (atan(2 − √3) = π/12), polygamma(1, 1/4) = "
                   "π² + 8 Catalan and polygamma(1, 3/4) = π² − 8 Catalan. Expressions with sec, csc, cot (sech, csch, "
                   "coth) are also searched through sin and cos (and tan through sin/cos), and trigonometric results go "
                   "through `trig_simplify` (constants detected: sec² − tan² → 1). Constant products and sums of circular functions at "
                   "rational multiples of π are evaluated exactly when they are rational or √r times a rational "
                   "(cos(π/9)cos(2π/9)cos(4π/9) = 1/8), proved by cyclotomic reduction.",
                   "Deterministic: the search is bounded by `max_states` (200) expanded states and `patience`, never by the "
                   "clock, so the result is the same on every machine. `patience=\"auto\"` (default) stops at a plateau: "
                   "max(8, n, 1.5 s) expansions without improvement, n the leaf count of the input and s the expansions it "
                   "took to reach the current best form (status `\"plateau\"`); `patience=k` (an integer) stops after k "
                   "expansions without improvement (the default was 50; 0 never stops). "
                   "`budget=Budget(seconds=s)` is only a hard abort (default 60 s), reported as status `\"time\"`.",
                   "Domain conditions: cancelling a common factor drops points where it vanishes; `report=True` lists those "
                   "factors in `conditions` (the result equals the input wherever they are nonzero).",
                   "Report keys: `value`, `cost_before`, `cost_after`, `trace` (`{action, result, cost}` from the input to `value`), "
                   "`states`, `status` (`\"complete\"`, `\"stalled\"`, `\"plateau\"`, `\"optimal\"`, `\"budget\"`, `\"time\"`), `trust` (`\"certified\"`: "
                   "every step is an exact kernel operation) and `conditions`.",
                   "Options: `measure` (`\"leaf_count\"` default, `\"tree_size\"`, `\"dag_size\"`, `\"term_count\"`, `\"depth\"`), "
                   "`max_candidates` (64 default moves per state). Moves are dicts `{path, op, indices, inner_op, var, prior}` "
                   "(see `default_actions`); `propose` returning `None` or `[]` falls back to the default moves.",
                   "Second stage (`moves=True`, default; `wolfsymb.simpsearch`): the rule database as moves at any "
                   "subexpression inside a bounded best-first search (24 states; `full=True` or `fullSimplify`: 80), "
                   "including a saturation move that applies all expanding rules at once so that a larger form can cancel, "
                   "and cancellation of sum terms (subsets up to 3, `fullSimplify` 4) whose sum `zerotest.is_zero` proves "
                   "zero, also after exact rewrites (Beta, Pochhammer, factorial, binomial through Gamma; erfc through erf). "
                   "Numerics never validate a step.",
                   "Functional equations and contiguous relations (`wolfsymb.simprules_data`, `wolfsymb.contiguous`): "
                   "the dilogarithm reflection, inversion and duplication formulas on their real intervals, "
                   "Li_{-1}, Li_{-2} closed forms, Hurwitz zeta and polygamma shifts, the three-term recurrences of Bessel J, Y, I, K "
                   "(reduced to a two-function basis; valid for every order and argument), the Lambert W identities, "
                   "positive-domain logarithm rules (`a^log b = b^log a`, `exp(a log x) = x^a`), parametric nested "
                   "radicals and Cassini's identity. Every rule states its domain and fires only when the assumptions prove it. "
                   "Closed forms of polygamma at integers and half-integers and of the Dirichlet eta function at even "
                   "integers are registered in `special_values`.",
                   "Mathematica: `Simplify` (with `TransformationFunctions` and `ComplexityFunction` playing the roles of "
                   "`propose` and `measure`)."],
          setup=SETUP + "p = symbol('p', positive=True)\nn = symbol('n', negative=True)\n",
          examples={"Basic examples": ["simplify(x/(x + 1) + 1/(x + 1))", "simplify(a*x + b*x + a*y + b*y)",
                                       "simplify(sin(x)**2 + cos(x)**2)"],
                    "Exact values": ["simplify(sin(pi/12)), simplify(cos(pi/5)), simplify(atan(2 - sqrt(3)))",
                                     "simplify(sec(x)**2 - tan(x)**2)", "simplify(polygamma(1, Fraction(1, 4)) - pi**2)"],
                    "Scope": ["simplify(sqrt(x*x), assumptions='x<=0', report=True)['value']",
                              "# Assumption-guarded rules:", "simplify(sqrt(p**2)), simplify(sqrt(n**2)), simplify(exp(log(x + 1)))",
                              "# Moves act inside function arguments and on selected terms of a sum:",
                              "e = exp((x**2 - 1)/(x - 1)) + y**2 + 2*y + 1\nr = simplify(e, report=True)\nr['value'], r['conditions']",
                              "[(s['action']['path'], s['action']['op'], s['action']['inner_op']) for s in r['trace']]"],
                    "Functional equations": ["simplify(polyLog(2, x) + polyLog(2, 1 - x) + log(x)*log(1 - x) - pi**2/6, assumptions='x > 0 && x < 1')",
                                             "n = symbol('n')\nsimplify(besselJ(n - 1, x) + besselJ(n + 1, x) - 2*n*besselJ(n, x)/x)",
                                             "simplify(polygamma(1, 1) - zeta(2))"],
                    "Options": ["simplify(1/(x**2 - 1) + x/(x + 1), measure='term_count')",
                                "# rationalize: numeric denominators are cleared by default; rationalize=False leaves them alone:",
                                "simplify(parse('1/(1 + sqrt(2))')), simplify(parse('1/(1 + sqrt(2))'), rationalize=False)",
                                "# rationalize=True also clears symbolic radicals; report=True shows the condition x - y != 0:",
                                "r = simplify(parse('1/(sqrt(x) + sqrt(y))'), rationalize=True, report=True)\nr['value'], r['conditions']",
                                "# denest: sqrt(3 + 2 sqrt(2)) = 1 + sqrt(2) unless denest=False:",
                                "simplify(parse('sqrt(3 + 2*sqrt(2))')), simplify(parse('sqrt(3 + 2*sqrt(2))'), denest=False)",
                                "# gamma: Gamma(x + 1)/Gamma(x) = x unless gamma=False:",
                                "simplify(parse('gamma(x + 1)/gamma(x)')), simplify(parse('gamma(x + 1)/gamma(x)'), gamma=False)",
                                "# powsimp: (1/2)^n (1 + sqrt(5))^n = ((1 + sqrt(5))/2)^n unless powsimp=False:",
                                "n = symbol('n')\nsimplify(parse('(1/2)^n*(1 + sqrt(5))^n')), simplify(parse('(1/2)^n*(1 + sqrt(5))^n'), powsimp=False)",
                                "# moves: equivalence cancellation proves the two terms equal (b > 0 and b < 1); moves=False skips it:",
                                "simplify(parse('sqrt((1 + b)/(1 - b)) - (1 + b)/sqrt(1 - b^2)'), assumptions='b > 0 && b < 1'), simplify(parse('sqrt((1 + b)/(1 - b)) - (1 + b)/sqrt(1 - b^2)'), assumptions='b > 0 && b < 1', moves=False)",
                                "# patience: the default 'auto' ends the search at a plateau; an integer is a fixed number of states without improvement:",
                                "simplify(parse('(1/x + 1/y)/(1/x - 1/y)')), simplify(parse('(1/x + 1/y)/(1/x - 1/y)'), patience=50)",
                                "# full=True: the larger budget of fullSimplify for the second stage:",
                                "simplify(parse('cosh(log(x)) - (x + 1/x)/2'), assumptions='x > 0', full=True)",
                                "# modulo: reduce by equations (wolfsymb.modsimp):",
                                "simplify(parse('sin(x)^2'), modulo=['cos(x) == 1/2'])",
                                "# A strategy that only proposes factor at the root:",
                                "simplify(x**2 + 2*x + 1, propose=lambda s: [{'path': [], 'op': 'factor', 'prior': 1.0}])"],
                    "Properties and relations": ["# The trace replays exactly with apply_action:",
                                                 "v = e\nfor s in r['trace']:\n    v = apply_action(v, s['action'])\nv == r['value']",
                                                 "# The result does not depend on the machine: the same states, the same value",
                                                 "simplify(e, report=True)['states'] == r['states']"],
                    "Possible issues": ["# Default merges are pairwise, so three-term groups need an explicit move:",
                                        "apply_action(y**2 + 2*y + 1 + exp(x), {'path': [], 'op': 'merge_terms', 'indices': [0, 1, 2], 'inner_op': 'factor'})",
                                        "# log(p^3) and 3 log(p) have the same leaf count; ties keep the first form found:",
                                        "simplify(log(p**3))"]},
          algorithms=SIMPLIFY_CREDITS,
          related=["default_actions", "apply_action", "measure", "merge_terms", "apply_op", "leaf_count", "Budget"],
          guides=G),
    entry("measure", [("measure(e, name)", "a complexity measure of e: `\"leaf_count\"` (default), `\"tree_size\"`, `\"dag_size\"`, `\"term_count\"` or `\"depth\"`.")],
          details=["`leaf_count` is Mathematica's `LeafCount` of the held FullForm (see `leaf_count`); `tree_size` counts nodes of the "
                   "expression tree, `dag_size` counts distinct nodes (shared subexpressions once), `term_count` the terms of the top-level "
                   "sum, `depth` the nesting depth.",
                   "Returned as a float; these are the costs minimised by `simplify`."],
          setup=SETUP,
          examples={"Basic examples": ["e = (x + 1)**2/(x - 1)\n[measure(e, m) for m in ['leaf_count', 'tree_size', 'dag_size', 'term_count', 'depth']]"],
                    "Properties and relations": ["measure((x + 1)**2) == leaf_count((x + 1)**2)"]},
          related=["simplify", "leaf_count", "stats", "poly_info"], guides=G),

    entry("default_actions", [("default_actions(e, max_candidates=64)", "the kernel's default candidate moves for e, breadth-first from the root.")],
          details=["Each move is a dict `{\"path\", \"op\", \"indices\", \"inner_op\", \"var\", \"prior\"}`: apply `op` at `subexpr(e, path)`; "
                   "for `op == \"merge_terms\"` apply `inner_op` to the sum of the chosen `indices` of that sum.",
                   "At each sum, product and power: `expand`, `together`, `cancel`, `factor`, `factor_terms`; at sums also `apart` and "
                   "`collect` in up to three symbols, and pairwise `merge_terms` of terms that are fractions or share a symbol.",
                   "These are the moves `simplify` tries when no strategy is given (or it returns nothing)."],
          setup=SETUP,
          examples={"Basic examples": ["[(m['path'], m['op']) for m in default_actions(1/x + 1/y, 5)]"],
                    "Scope": ["acts = default_actions(1/x + 1/y + y, 64)\n[(m['op'], m['indices'], m['inner_op'], m['var']) for m in acts if m['op'] in ('merge_terms', 'apart')][:4]",
                              "len(default_actions(exp((x**2 - 1)/(x - 1)) + y**2 + 2*y + 1))"]},
          algorithms=SEARCH_CREDITS,
          related=["apply_action", "simplify", "subexpr"], guides=G),

    entry("apply_action", [("apply_action(e, move)", "applies one move (a dict as returned by `default_actions`) with exactly the semantics of `simplify`.")],
          details=["Keys: `path` (indices into `Expr.args`), `op` (`expand`, `together`, `cancel`, `factor`, `factor_terms`, `apart`, "
                   "`collect` or `merge_terms`), `indices` and `inner_op` for merges, `var` for `apart`/`collect`; missing keys default.",
                   "Only value-preserving operations are accepted; `numerator`, `denominator` and unknown names raise `UnsupportedDomainError`.",
                   "The spine above the path is rebuilt through L0 (as `replace_at`)."],
          setup=SETUP,
          examples={"Basic examples": ["apply_action(1/x + 1/y, {'path': [], 'op': 'together'})",
                                       "apply_action(sin(x**2 + 2*x + 1), {'path': [0], 'op': 'factor'})"],
                    "Scope": ["apply_action(1/x + 1/y + y, {'path': [], 'op': 'merge_terms', 'indices': [1, 2], 'inner_op': 'together'})",
                              "apply_action(1/(x**2 - 1) + y, {'path': [], 'op': 'apart', 'var': x})"],
                    "Possible issues": ["# raises: numerator does not preserve the value\napply_action(1/x + 1/y, {'path': [], 'op': 'numerator'})"]},
          algorithms=SEARCH_CREDITS,
          related=["default_actions", "simplify", "apply_op", "replace_at"], guides=G),

    entry("apply_op", [("apply_op(e, op)", "applies a named operation: `expand`, `together`, `cancel`, `factor`, `factor_terms`, `numerator`, `denominator`."),
                       ("apply_op(e, op, v)", "for `apart` and `collect`, which need a variable.")],
          details=["A dispatcher by name for search code and interchange; unlike `apply_action` it also accepts `numerator` and `denominator`.",
                   "Unknown names, or `apart`/`collect` without a variable, raise `UnsupportedDomainError`.",
                   "`budget=Budget(seconds=s)` sets a cooperative time limit."],
          setup=SETUP,
          examples={"Basic examples": ["apply_op(1/(x**2 - 1), 'apart', x)", "apply_op(x/2 + 1/y, 'denominator')"],
                    "Possible issues": ["# raises: apart needs a variable\napply_op(1/(x**2 - 1), 'apart')"]},
          related=["apply_action", "merge_terms", "simplify"], guides=G),

    entry("merge_terms", [("merge_terms(e, indices, op=\"together\")", "applies `op` to the sum of the chosen terms (indices into `e.args`) of a sum and rebuilds the sum."),
                          ("merge_terms(e, indices, op, variable)", "for `apart` and `collect`.")],
          details=["`op` is one of `together`, `cancel`, `factor`, `expand`, `factor_terms`, `apart`, `collect`; at least two distinct, "
                   "in-range indices are required.",
                   "`e.args` lists a sum's constant first (if nonzero), then its terms in canonical order.",
                   "L0 caveat (ADR-003): a numeric multiple of a sum is flattened into the enclosing sum, so `factor_terms` on a subset of "
                   "a larger sum gives back the original terms (a neutral move)."],
          setup=SETUP,
          examples={"Basic examples": ["e = z + 1/x + 1/y\ne.args", "merge_terms(e, [1, 2])"],
                    "Scope": ["merge_terms(x**2 + 2*x + 1 + y, [0, 1, 2], 'factor')"],
                    "Possible issues": ["# A numeric multiple of a sum is flattened back (neutral move):",
                                        "merge_terms(2*x + 4*y + z, [0, 1], 'factor_terms')",
                                        "# raises: at least two terms\nmerge_terms(z + 1/x, [0])"]},
          related=["apply_op", "apply_action", "default_actions", "factor_terms"], guides=G),

    # ------------------------------------------------------------ modular evaluation
    entry("evaluate_mod", [("evaluate_mod(e, vars, points, p)", "the values of a rational expression at many integer points modulo a prime p < 2⁶²; `None` where a denominator vanishes.")],
          details=["Each row of `points` gives the values of `vars`; values are reduced mod p first.",
                   "`I` requires p ≡ 1 (mod 4) and maps to the square root of −1 returned by FLINT's `n_sqrtmod`.",
                   "Calls, constants (π, e, …) and non-integer powers raise `UnsupportedDomainError`.",
                   "The expression is compiled once into a straight-line program over its DAG; the points are evaluated in word-size "
                   "modular arithmetic. Use it for fast per-step checks; `equivalent` remains the exact decision."],
          setup=SETUP,
          examples={"Basic examples": ["evaluate_mod((x**2 + 1)/(x - 1), [x], [[2], [1], [3]], 13)"],
                    "Scope": ["evaluate_mod(x*y/3 - 1, [x, y], [[1, 3], [2, 5]], 101)", "evaluate_mod(x**2 + I, [x], [[1], [2]], 13)"],
                    "Applications": ["# A probabilistic identity check: a nonzero rational function of degree d vanishes at a random point with probability <= d/p:",
                                     "import random\nrandom.seed(1)\np = 2**61 - 1\npts = [[random.randrange(p) for _ in range(2)] for _ in range(5)]\nevaluate_mod(1/(x - y) - 1/(x + y) - 2*y/(x**2 - y**2), [x, y], pts, p)"],
                    "Possible issues": ["# raises: I needs p = 1 mod 4\nevaluate_mod(x**2 + I, [x], [[1]], 11)",
                                        "# raises: functions are not evaluated modulo p\nevaluate_mod(sin(x), [x], [[1]], 13)"]},
          algorithms="""
- Word-size modular arithmetic with FLINT's `n_mulmod2_preinv`, `n_invmod` and `n_sqrtmod`.
- Probabilistic identity testing: J. T. Schwartz, *Fast probabilistic algorithms for verification of polynomial
  identities*, J. ACM 27 (1980), [doi:10.1145/322217.322225](https://doi.org/10.1145/322217.322225); R. Zippel (1979).
""",
          related=["equivalent", "together", "solve_linear"], guides=G),

    # ------------------------------------------------------------ linear systems
    entry("solve_linear", [("solve_linear(equations, unknowns)", "the exact solution of a linear system with coefficients in Q(i)(parameters)."),
                           ("solve_linear(equations, unknowns, method=m)", "chooses the algorithm: `\"auto\"`, `\"modular\"`, `\"dixon\"`, `\"interpolation\"` or `\"elimination\"`."),
                           ("solve_linear(equations, unknowns, modulus=p)", "solves over F_p.")],
          details=["Mathematica: `Solve[eqs, vars]` for linear systems, `LinearSolve`, `RowReduce`; `Solve[..., Modulus -> p]`.",
                   "Equations are expressions equal to zero, `(lhs, rhs)` tuples, or strings (parsed). Coefficients may contain "
                   "parameters, I and atoms (`sin(a)`, `sqrt(2)`); a nonlinear term in the unknowns raises `UnsupportedDomainError`.",
                   "Returns a `LinearSolution`: a dict `{unknown: value}` for the pivot unknowns, whose values may contain the free unknowns, "
                   "with attributes `free` (undetermined unknowns), `rank`, `consistent` and `method`. An inconsistent system gives an empty "
                   "mapping with `consistent == False`.",
                   "`\"auto\"`: square numeric real systems with n ≥ 30 use p-adic (Dixon) lifting (dense or sparse); other numeric systems the "
                   "modular method; one parameter and more than 8 equations interpolation; otherwise elimination.",
                   "`modulus=p`: numeric coefficients only (parameters raise), values in 0 … p−1.",
                   "Every solution is checked exactly before it is returned.",
                   "Sums of number × unknown terms are read directly without polynomial conversion; build large equations with `add`."],
          setup=SETUP,
          examples={"Basic examples": ["solve_linear([x + y - 3, x - y - 1], [x, y])",
                                       "solve_linear([a*x + y - 1, x - a*y], [x, y])"],
                    "Scope": ["# Underdetermined: values in terms of the free unknowns:", "s = solve_linear([x + y + 1], [x, y])\ns, s.free, s.rank",
                              "# Inconsistent:", "s = solve_linear([x + y - 3, x + y - 4], [x, y])\ns.consistent, dict(s)",
                              "# Gaussian coefficients and (lhs, rhs) pairs:", "solve_linear([(x + I*y, 1), (x - I*y, 2)], [x, y])",
                              "# Atoms in coefficients, strings as equations:", "solve_linear([sin(a)*x - 1], [x])",
                              "solve_linear(['x + 2*y - 1', '3*x + 4*y'], [x, y])"],
                    "Options": ["solve_linear([x + t*y - 1, t*x + y], [x, y], method='interpolation')",
                                "solve_linear([x + y/2 - 3, x - y - 1], [x, y], modulus=7)",
                                "xs = symbols(' '.join(f'u{i}' for i in range(30)))\neqs = [add(*[((7*i + 3*j) % 11 - 5)*xs[j] for j in range(30)]) + xs[i] - (i + 1) for i in range(30)]\ns = solve_linear(eqs, xs)\ns.method, s.rank, s[xs[0]]"],
                    "Applications": ["# One parameter, 10 equations: modular evaluation and rational interpolation:",
                                     "ys = symbols(' '.join(f'y{i}' for i in range(10)))\ns = solve_linear([(t + i)*ys[i] - ys[(i + 1) % 10] - 1 for i in range(10)], ys)\ns.method, denominator(s[ys[0]])"],
                    "Properties and relations": ["# Substituting back gives zero:",
                                                 "eqs = [a*x + b*y - 1, x - y + a]\ns = solve_linear(eqs, [x, y])\n[together(substitute(e, s)) for e in eqs]"],
                    "Possible issues": ["# raises: modular needs numeric coefficients\nsolve_linear([x + t*y - 1, t*x + y], [x, y], method='modular')",
                                        "# raises: not linear in the unknowns\nsolve_linear([x*y - 1], [x, y])",
                                        "# raises: parameters are not supported modulo p\nsolve_linear([x + a*y - 3, x - y - 1], [x, y], modulus=7)"]},
          algorithms=LINEAR_CREDITS,
          related=["together", "substitute", "add", "evaluate_mod", "quotient_ring"], guides=G),


    # ------------------------------------------------------------ polynomial systems
    entry("groebner_basis", [("groebner_basis(polys, gens)", "the reduced Gröbner basis in degrevlex, sorted by decreasing leading monomial."),
                             ("groebner_basis(polys, gens, order)", "with order `\"lex\"`, `\"deglex\"` or `\"degrevlex\"`; the first generator is the largest."),
                             ("groebner_basis(polys, gens, modulus=p)", "over F_p (p < 2³¹, rational coefficients)."),
                             ("groebner_basis(polys, gens, modulus=p, probabilistic=False)", "over F_p with exact linear algebra.")],
          details=["Mathematica: `GroebnerBasis[polys, gens, MonomialOrder -> DegreeReverseLexicographic]`.",
                   "Coefficients in Q(i) use F4: multi-modular over Q, with the trace of the first prime replayed for the others. Every "
                   "element has leading coefficient 1.",
                   "Other symbols are parameters and the basis is computed over Q(i)(parameters); every element is then primitive "
                   "over Q[parameters]. One real parameter uses evaluation and interpolation (F4 replays at many values of the "
                   "parameter, rational reconstruction in it; katsura-5 with a parameter: 0.26 s, Mathematica 3.8 s); "
                   "two or more parameters: the first prime learns which monomials occur, one parameter at a time "
                   "(Zippel), later primes interpolate sparsely in the outer parameters, and the numerators over a common "
                   "denominator are lifted (katsura-4 with two: 0.29 s, Mathematica 12.9 s; katsura-5 with two: 8.5 s, "
                   "Mathematica over 20 minutes; katsura-4 with four: 5.5 s, Buchberger 235 s); when the "
                   "interpolation has no plan (coefficients with thousands of terms) the generic Buchberger engine is used.",
                   "Over F_p the F4 linear algebra is Monte-Carlo by default: blocks of rows are replaced by random "
                   "combinations, reduced until several in a row vanish (a premature stop has probability below 1e-12 per "
                   "block); `probabilistic=False` reduces every row. Over Q the trace is learned exactly and the result is "
                   "checked at an independent prime.",
                   "Lex on a zero-dimensional ideal is computed as grevlex followed by FGLM, per prime (F4 directly in lex lets "
                   "intermediate degrees run away: katsura-4 in lex takes 2 ms this way).",
                   "The result over Q is accepted when a further prime reproduces the reconstruction (probabilistic, as msolve and "
                   "Singular's `modStd`).",
                   "`quotient_ring` uses the same engine; its `basis` is this basis."],
          setup=SETUP,
          examples={"Basic examples": ["groebner_basis([x**2 + y**2 - 1, x - y], [x, y], 'lex')",
                                       "groebner_basis([x**2 + y**2 - 1, x - y], [x, y])"],
                    "Scope": ["# Over F_7:", "groebner_basis([x**2 + y**2 - 1, x - y], [x, y], modulus=7)",
                              "# Gaussian coefficients:", "groebner_basis([x**3 - I, y**2 - x - I], [x, y], 'lex')",
                              "# The unit ideal:", "groebner_basis([x*y - 1, x], [x, y])",
                              "# Parameters:", "groebner_basis([x**2 + a*y**2 - 1, x - y], [x, y])"],
                    "Applications": ["# Cyclic-5 (20 elements):", "len(groebner_basis([x+y+z+t+b, x*y+y*z+z*t+t*b+b*x, x*y*z+y*z*t+z*t*b+t*b*x+b*x*y, "
                                     "x*y*z*t+y*z*t*b+z*t*b*x+t*b*x*y+b*x*y*z, x*y*z*t*b-1], [x, y, z, t, b]))"]},
          algorithms=GROEBNER_CREDITS,
          related=["solve", "quotient_ring", "factor", "solve_linear"], guides=G),

    entry("solve", [("solve(equations, unknowns)", "the solutions of a zero-dimensional polynomial system with rational coefficients, as a `Solutions` object."),
                    ("solve(equations, unknowns, assumptions=conditions, report=True)", "filtered exact candidates and retained domain conditions; see AssumedSolutions."),
                    ("solve(equations, unknowns)", "with parameters (symbols that are not unknowns) or infinitely many solutions: the generic solutions as `ParametricSolutions`.")],
          details=["Mathematica: `Solve[eqs, vars]` (exact, `Root` objects) and `NSolve[eqs, vars]` (numerical).",
                   "Equations are expressions equal to zero, `(lhs, rhs)` pairs, or strings with `==`.",
                   "The result holds a rational univariate representation: t a linear form of the unknowns, m(t) = 0 squarefree, "
                   "each unknown = g(t)/m'(t). `len` is the number of distinct solutions, `dimension` the number with multiplicity.",
                   "`exact()`: rationals, square roots (quadratic factors of m), otherwise `AlgebraicNumber`; `numeric(digits)` and "
                   "`real(digits)`: certified balls.",
                   "Gaussian coefficients work as well (both embeddings of i modulo primes p ≡ 1 mod 4); their `real()` solutions "
                   "are real to the requested accuracy and marked `certified=False`.",
                   "Parameters and positive dimension: the independent unknowns (`ideal_dimension` at random parameter values) "
                   "join the parameters, and the solutions over Q(parameters) come from a lex basis with a separating element T "
                   "(an unknown, in the given order, or a linear form) in shape position: each unknown = −r(T)/c, T a root of an "
                   "irreducible factor of m(T) over Q[parameters]. Factors of degree 1 and 2 give rational functions and square "
                   "roots, higher degrees `AlgebraicFunction`. The solutions are generic, with sufficient `conditions`, "
                   "`cases()` for the special parameter values and `multiplicities()` (see `ParametricSolutions`)."],
          setup=SETUP,
          examples={"Basic examples": ["solve([x*x], [x], assumptions='x>=0', report=True)['value'].exact()",
                                       "S = solve([x**2 + y**2 - 5, x*y - 2], [x, y])\nlen(S), S.exact()",
                                       "solve([x**2 - 2*x - 1, y - x + 1], [x, y]).exact()"],
                    "Scope": ["# Multiple solutions: dimension counts multiplicities:",
                              "S = solve([x**2 + y + z - 1, x + y**2 + z - 1, x + y + z**2 - 1], [x, y, z])\nlen(S), S.dimension, S.multiplicities()",
                              "# Complex solutions only:", "S = solve([x**2 + 1, y - x], [x, y])\nS.exact(), S.real()",
                              "# Strings and pairs:", "len(solve(['x^2 == 2', (y, x + 1)], ['x', 'y']))",
                              "# Gaussian coefficients (a Bethe-type equation):", "solve([(t + I/2)**3 - (t - I/2)**3], [t]).exact()"],
                    "Applications": ["# Katsura-6: 64 solutions, 32 real:",
                                     "u = symbols('u0 u1 u2 u3 u4 u5 u6')\neqs = [u[0]**2 + 2*sum(v**2 for v in u[1:]) - u[0]] + "
                                     "[sum(u[abs(l)]*u[abs(m - l)] for l in range(-6, 7) if abs(m - l) <= 6) - u[m] for m in range(1, 6)] + "
                                     "[u[0] + 2*sum(u[1:]) - 1]\nS = solve(eqs, list(u))\nlen(S), len(S.real())"],
                    "Generalizations & extensions": ["# Parameters:", "solve([x**2 + y**2 - a, x - y - b], [x, y]).exact()",
                                                     "# Infinitely many solutions: x is free:", "solve([x*y - 1], [x, y]).exact()",
                                                     "S = solve([x**3 - a*x + b, y - x**2], [x, y])\nS, S[0][y]"]},
          algorithms=SOLVE_CREDITS,
          related=["Solutions", "ParametricSolutions", "AlgebraicNumber", "groebner_basis", "solve_linear"], guides=G),

    entry("Solutions", [("S.exact()", "the solutions as dicts unknown → value (rational, radical or AlgebraicNumber), grouped by the factors of m."),
                        ("S.numeric(digits=30)", "certified complex balls for all solutions."),
                        ("S.real(digits=30)", "the real solutions (certified)."),
                        ("S.rur", "the representation {\"T\", \"t\", \"m\", \"mu\", \"g\"}."),
                        ("len(S), S.dimension, S.multiplicities()", "distinct solutions, solutions with multiplicity, multiplicities in the order of exact().")],
          details=["Iterating gives `exact()`. A solution with multiplicity e has a t-value that is an e-fold root of mu, the minimal "
                   "polynomial of t.",
                   "`numeric` and `real` order the solutions by the t-values as roots of m (real ones increasing first)."],
          setup=SETUP,
          examples={"Basic examples": ["S = solve([x**3 - x - 1, y - x**2], [x, y])\nS.rur",
                                       "[{k: str(v) for k, v in s.items()} for s in S.numeric(15)]"]},
          related=["solve", "AlgebraicNumber"], guides=G),

    entry("ParametricSolutions", [("S.exact()", "the generic solutions as dicts unknown → value (free unknowns map to themselves)."),
                                  ("S.parameters, S.free", "the symbols the solutions depend on, and the free unknowns among them."),
                                  ("S.conditions", "irreducible polynomials in the parameters: where none vanishes, the generic solutions are exactly the solutions."),
                                  ("S.cases()", "[(g, solutions)]: the system solved on each hypersurface g = 0, recursively (each result has its own cases())."),
                                  ("S.multiplicities()", "the generic multiplicity of each solution, in the order of exact()."),
                                  ("S.at(values)", "the exact `Solutions` of the system at {parameter: number}."),
                                  ("len(S), S.dimension", "the number of generic solutions, and the dimension of the solution set.")],
          details=["The conditions are sufficient: the lex leading coefficients of the basis (where they do not vanish, the "
                   "basis specialises, Kalkbrener), the leading coefficients of the factors of m(T), their discriminants and "
                   "pairwise resultants (no two solutions merge). Outside their zero set the specialised system has exactly the "
                   "generic solutions, all distinct. They may include hypersurfaces where only the separating element T "
                   "degenerates (x² = a, y² = b with T = x + 2y gives a − 4b); `cases()` then finds the same solutions.",
                   "`cases()` adds g = 0 to the system and makes a parameter of g of lowest degree an unknown (a free unknown "
                   "already is one), so the case results list that parameter too; together with the generic solutions they "
                   "describe every parameter value, recursively.",
                   "`multiplicities()` solves exactly at a random point of the parameters and matches the solutions to the "
                   "components through T.",
                   "Iterating gives `exact()`; `components` holds, per irreducible factor f(T), the coefficients of f and each "
                   "unknown as (h, c) with unknown = h(T)/c."],
          setup=SETUP,
          examples={"Basic examples": ["S = solve([a*x**2 - 1], [x])\nS.exact(), S.conditions",
                                       "S.at({a: 4}).exact()",
                                       "S.cases()"],
                    "Properties and relations": ["# Tangency of a line and a circle: the case 2a = b^2 has one double point",
                                                 "S = solve([x**2 + y**2 - a, x - y - b], [x, y])\nS.conditions",
                                                 "[(g, R.exact()) for g, R in S.cases()]",
                                                 "solve([(x - a)**2*(x - 1)], [x]).multiplicities()"],
                    "Scope": ["# A circle: y is free:", "solve([x**2 + y**2 - 1], [x, y]).exact()"]},
          related=["solve", "AlgebraicFunction", "Solutions"], guides=G),

    entry("AlgebraicFunction", [("v.at(values)", "the deg f values at {parameter: number}: exact expressions or AlgebraicNumber."),
                                ("v.f, v.h, v.index", "coefficients of f over Q[parameters] (in θ, low to high), of h, and the root number.")],
          details=["The value h(θ), θ a root of the irreducible f over Q(parameters): one of the deg f conjugate solutions of a "
                   "parametric system. The `index` only distinguishes the conjugates; after `at` the roots are numbered as in "
                   "`AlgebraicNumber`."],
          setup=SETUP,
          examples={"Basic examples": ["v = solve([x**3 - a*x + b, y - x**2], [x, y])[0][y]\nv",
                                       "v.at({a: 3, b: 1})"]},
          related=["ParametricSolutions", "AlgebraicNumber"], guides=G),

    entry("ideal_dimension", [("ideal_dimension(polys, gens)", "(dimension, independent generators): the dimension of the solution set and a maximal independent set.")],
          details=["Mathematica: `Dimension` from the `GroebnerBasis` package; Singular `dim`, `indepSet`.",
                   "The dimension is 0 for finitely many solutions, −1 for none (the unit ideal). The independent generators are a "
                   "largest set U such that no leading monomial of the degrevlex basis involves only variables of U "
                   "(Kredel–Weispfenning); along the solution set they can be chosen freely, generically.",
                   "Rational coefficients; at most 24 generators."],
          setup=SETUP,
          examples={"Basic examples": ["ideal_dimension([x*y - 1, y*z], [x, y, z])", "ideal_dimension([x**2 + y**2 + z**2 - 1], [x, y, z])"],
                    "Scope": ["ideal_dimension([x - 1, y - 2], [x, y]), ideal_dimension([x, x - 1], [x, y])"]},
          algorithms="- H. Kredel and V. Weispfenning, *Computing dimension and independent sets for polynomial ideals*, J. Symbolic Comput. 6 (1988). The degrevlex basis by F4 (see `groebner_basis`).",
          related=["groebner_basis", "solve"], guides=G),

    entry("AlgebraicNumber", [("a.n(digits=30)", "a certified ball for the value."),
                              ("a.minimal_polynomial(x)", "its minimal polynomial over Q."),
                              ("a.to_mathematica()", "the value written with Mathematica's `Root`.")],
          details=["The value h(θ), θ the root number `index` (0-based) of the irreducible polynomial f: real roots in increasing "
                   "order, then complex roots by real part, conjugates together with the negative imaginary part first (Mathematica's "
                   "`Root` order)."],
          setup=SETUP,
          examples={"Basic examples": ["a = solve([x**3 - x - 1, y - x**2], [x, y])[0][x]\na",
                                       "a.n(20), a.minimal_polynomial(t)"]},
          related=["solve", "Solutions"], guides=G),

    # ------------------------------------------------------------ code generation
    entry("generate_code", [("generate_code(outputs, inputs)", "C source of a batch evaluator `void ws_eval(const double* in, double* out, long n)`."),
                            ("generate_code(outputs, inputs, target=\"cuda\")", "the same program as a CUDA kernel, one thread per point."),
                            ("generate_code(outputs, inputs, complex=True, name=\"f\")", "double complex arithmetic (interleaved real and imaginary parts), custom function name.")],
          details=["Mathematica: `CForm`, `Experimental`OptimizeExpression`, `Compile[..., CompilationTarget -> \"C\"]`.",
                   "Point k reads `in[k*nin …]` and writes `out[k*nout …]` (twice as many doubles when `complex=True`).",
                   "One straight-line program over the shared DAG of all outputs: each common subexpression is computed once, integer "
                   "powers are multiplication chains, exponents ±½ use `sqrt`.",
                   "Built-in functions map to `<math.h>` / `<complex.h>` (`Gamma` → `tgamma` for real arguments). User functions, `zeta` "
                   "and `polygamma` raise `UnsupportedDomainError`.",
                   "`outputs` may be one expression or a list; `inputs` are symbols."],
          setup=SETUP,
          examples={"Basic examples": ["print(generate_code(x**3 + sqrt(x), [x]))"],
                    "Options": ["print(generate_code(x**2*y, [x, y], target='cuda'))", "print(generate_code(I*x**2, [x], complex=True))"],
                    "Properties and relations": ["# Shared subexpressions are computed once:",
                                                 "src = generate_code([sin(x + y)**2, sin(x + y)**3], [x, y])\nsrc.count('sin(')"],
                    "Possible issues": ["# raises: user functions have no numerical code\nf = function('f', 1)\ngenerate_code(f(x), [x])"]},
          algorithms=CODEGEN_CREDITS,
          related=["compile_expressions", "codegen.compile", "CompiledFunction", "evaluate", "jacobian"], guides=G),

    entry("compile_expressions", [("compile_expressions(outputs, inputs)", "compiles expressions with the system C compiler into a `CompiledFunction` for fast batch evaluation in double precision."),
                                  ("compile_expressions(outputs, inputs, jacobian=True)", "also returns the Jacobian of the outputs with respect to the inputs."),
                                  ("compile_expressions(outputs, inputs, complex=True)", "double complex arithmetic.")],
          details=["The top-level name of `wolfsymb.codegen.compile` (renamed to avoid Python's built-in `compile`).",
                   "Mathematica: `Compile[{x, y}, expr, CompilationTarget -> \"C\"]`.",
                   "The C program of `generate_code` is compiled with `$CC` (default `cc`) and `flags=(\"-O3\",)` into a shared library cached "
                   "by content in `$WOLFSYMB_CACHE` (default: a `wolfsymb-codegen` directory in the temporary directory); recompiling the "
                   "same expressions loads the cached library.",
                   "`jacobian=True` differentiates symbolically (forward mode, `jacobian`) and compiles values and derivatives in one program.",
                   "Needs NumPy and a C compiler at run time."],
          setup=SETUP,
          examples={"Basic examples": ["f = compile_expressions([x**2*y + sin(x), x*y], [x, y])\nf", "f([[1.0, 2.0], [0.5, 0.25]])"],
                    "Options": ["g = compile_expressions(x**2*y, [x, y], jacobian=True)\ng([1.0, 2.0])",
                                "h = compile_expressions(sqrt(x)*exp(I*x), [x], complex=True)\nh([1.0])"],
                    "Properties and relations": ["# Agrees with exact evaluation:",
                                                 "f = compile_expressions(x**3 - 2*x, [x])\nfloat(f([1.5])[0]) == float(Fraction(3, 2)**3 - 3)"]},
          algorithms=CODEGEN_CREDITS,
          related=["codegen.compile", "CompiledFunction", "generate_code", "jacobian"], guides=G),

    entry("codegen.compile", [("codegen.compile(outputs, inputs, complex=False, jacobian=False, flags=(\"-O3\",))", "the compiler behind `compile_expressions`: C code generation, system compiler, cached shared library.")],
          module="wolfsymb.codegen",
          details=["Same function as `compile_expressions`; see that page for the details.",
                   "`flags` are passed to the C compiler (`$CC`, default `cc`); the cache key includes the source, the flags and the platform."],
          setup=SETUP,
          examples={"Basic examples": ["f = codegen.compile([x*y, x + y], [x, y])\nf([3.0, 4.0])",
                                       "codegen.compile(x*y, [x, y]).operations"],
                    "Options": ["g = codegen.compile(x**2*y, [x, y], jacobian=True, flags=('-O2',))\ng([[1.0, 2.0]])"]},
          algorithms=CODEGEN_CREDITS,
          related=["compile_expressions", "CompiledFunction", "generate_code"], guides=G),

    entry("CompiledFunction", [("f(points)", "evaluates a compiled function on an array of shape (n, nin) (or one point); returns shape (n, nout), plus the (n, nout, nin) Jacobian when compiled with `jacobian=True`."),
                               ("f(points, threads=k)", "splits large batches (n ≥ 20000) over k threads."),
                               ("f(points, status=True)", "also returns an int8 status array of shape (n, nout): indices into `BATCH_STATUS`."),
                               ("f.chunks(points, size=65536)", "yields (start, values, status) per block of at most `size` points.")],
          details=["Returned by `compile_expressions` / `codegen.compile`. Attributes: `nin`, `nout`, `complex`, `jacobian`, `source` "
                   "(the C program), `operations` (DAG operations), `library` (path of the shared library).",
                   "Inputs are converted to contiguous `float64` (or `complex128`) arrays; a wrong number of inputs per point raises `ValueError`.",
                   "Large batches run in parallel: ctypes releases the GIL, so chunks evaluate concurrently (default threads: "
                   "min(`get_threads()`, 8)).",
                   "Status per point and output (GFX-CORE-005): `finite`; `domainInvalid` for NaN computed from finite inputs "
                   "(outside the real domain, 0/0, an undefined phase, an undecided condition, a non-real value where a real one "
                   "is needed); `nonfinite` for ±inf (a pole or overflow) or NaN propagated from a non-finite input. Unsupported "
                   "functions are rejected when compiling. The double program cannot tell an invalid operation from an "
                   "overflowing intermediate (inf − inf): use `evaluate_batch` where that matters.",
                   "`chunks` slices `points` (an array or a numpy memmap), so memory stays bounded by the block; stopping the "
                   "iteration stops the work, a running block finishes (compiled code is not interruptible)."],
          setup=SETUP + "f = compile_expressions([x*y, x - y], [x, y], jacobian=True)\n",
          examples={"Basic examples": ["f", "values, jac = f([[1.0, 2.0], [3.0, 5.0]])\nvalues", "jac[1]",
                                       "g = compile_expressions([1 / x, log(x)], [x])\ng([[0.0], [-1.0], [2.0]], status=True)",
                                       "[(lo, s.tolist()) for lo, v, s in g.chunks([[1.0], [0.0], [-1.0]], size=2)]"],
                    "Scope": ["f.nin, f.nout, f.jacobian, f.operations", "print(f.source.splitlines()[0])"],
                    "Possible issues": ["# raises: two inputs per point are expected\nf([1.0, 2.0, 3.0])"]},
          algorithms=CODEGEN_CREDITS,
          related=["compile_expressions", "codegen.compile", "generate_code"], guides=G),

    # ------------------------------------------------------------ entry point
    entry("run", [("run(text)", "evaluates text containing operations (series, limits, expand, factor, N, ...) in FacetIR surface syntax."),
                  ("run(text, dialect=\"mathematica\")", "the same in Mathematica syntax: `Series[f, {x, 0, 4}]`, `Limit[...]`, `Factor[...]`, `N[e, d]`, `D[f, x]`.")],
          details=["Returns an expression, a `Series`, a limit value or a `Ball` (numerical value), according to the outermost operation.",
                   "FacetIR ↔ Mathematica: `series[x -> a](f) @ need(order(n))` ↔ `Series[f, {x, a, n}]`; `lim[x -> a](f) @ from(above)` ↔ "
                   "`Limit[f, x -> a, Direction -> \"FromAbove\"]`; `normal(S)` ↔ `Normal[S]`; `seriesCoefficient(f, x, a, n)` ↔ "
                   "`SeriesCoefficient[f, {x, a, n}]`; `expand`, `together`, `cancel`, `factor` ↔ `Expand`, `Together`, `Cancel`, `Factor`; "
                   "`N(e) @ need(digits(d))` ↔ `N[e, d]`. The point `inf` (Mathematica `Infinity`) is +∞.",
                   "The default dialect follows `set_syntax`. `symbols={name: expr}` binds identifiers; `strict=True` makes unknown "
                   "identifiers an error instead of new symbols; `context` selects the context.",
                   "Options of the polynomial operations: `expand(e) @ need(modulus(p))` ↔ `Expand[e, Modulus -> p]` (also "
                   "`together`, `cancel`, `factor`; p a word-size prime, `Modulus -> 0` is the default) and "
                   "`factor(e) @ need(gaussian)` ↔ `Factor[e, GaussianIntegers -> True]` or `Extension -> I`. Other options "
                   "are rejected, not ignored. Other heads are kept as unevaluated calls.",
                   "Mathematica's LibraryLink bridge (`mathematica/WolfSymb.wl`, `WolfSymbRun[expr]`) calls this function."],
          setup=SETUP,
          examples={"Basic examples": ["run('series[x -> 0](sin(x)/x) @ need(order(4))')",
                                       "run('Series[Sin[x]/x, {x, 0, 4}]', dialect='mathematica')"],
                    "Scope": ["run('lim[x -> 0](sin(x)/x)')", "run('Limit[(1 + 1/n)^n, n -> Infinity]', dialect='mathematica')",
                              "run('N(pi) @ need(digits(30))')", "run('Factor[x^4 - 1]', dialect='mathematica')",
                              "run('D[x^3 Sin[x], x]', dialect='mathematica')",
                              "run('SeriesCoefficient[Exp[x], {x, 0, 5}]', dialect='mathematica')"],
                    "Options": ["run('expand(c*(x + 1))', symbols={'c': a})",
                                "run('Factor[x^4 + 1, Modulus -> 2]', dialect='mathematica')",
                                "run('factor(x^4 + 1) @ need(gaussian)')",
                                "# raises: strict mode rejects undeclared identifiers\nrun('Together[1/x + 1/y]', dialect='mathematica', strict=True)"],
                    "Possible issues": ["# raises: unsupported options are errors, not ignored\nrun('Expand[(x + 1)^2, Trig -> True]', dialect='mathematica')"]},
          related=["parse", "series", "limit", "evaluate", "expand", "factor", "set_syntax"], guides=G),
]


# Script (.ws) examples for the names that scripts share with the Python functions.
WS_SCRIPTS = {
    'groebner_basis': 'groebnerBasis({x^2 + y, x y - 1}, {x, y})',
    'solve': 'solve(x^2 - 3 x + 2, x)',
    'simplify': 'simplify((x^2 - 1)/(x - 1))',
    'expand': 'expand((x + 1)^3)',
    'factor': 'factor(x^2 - 1)',
    'together': 'together(1/x + 1/y)',
    'apart': 'apart(1/(x (x + 1)), x)',
    'cancel': 'cancel((x^2 - 1)/(x - 1))',
    'collect': 'collect(expand((x + y)^2) + x, x)',
    'resultant': 'resultant(x^2 - a, x - b, x)',
    'discriminant': 'discriminant(a x^2 + b x + c, x)',
    'numerator': 'numerator(a/b)',
    'denominator': 'denominator(a/b)',
}
for _e in ENTRIES:
    if _e.name in WS_SCRIPTS:
        _e.examples.setdefault("Scripts", []).append("%ws\n" + WS_SCRIPTS[_e.name])


# One explicit call for every documented option (tests/unit/test_reference_examples_coverage.py).
OPTION_EXAMPLES = {
    'polynomial_ring': ["Rp, (p, q) = polynomial_ring('p q', coefficients='QQ', order='lex')\nRp.order"],
    'PolyElement.degree': ["R = PolynomialRing(['u', 'v'])\nu, v = R.gens\n((u + v)**3 * v).degree(var=u)"],
    'PolynomialRing': ["PolynomialRing(['u', 'v'], order='lex').order", "PolynomialRing(['u', 'v'], coefficients='QQ', order='grevlex').order"],
    'apply_op': ["apply_op(1/(x**2 - 1), 'apart', variable=x)"],
    'codegen.compile': ['f = codegen.compile([x**2 + 1], [x], complex=False)\nf'],
    'default_actions': ['len(default_actions(1/x + 1/y + y, max_candidates=3))'],
    'generate_code': ["generate_code([x**2 + 1], [x], name='square_plus_one')[:120]"],
    'groebner_basis': ['groebner_basis([x**2 + y, x*y - 1], [x, y], modulus=7, probabilistic=False)'],
    'poly_info': ['poly_info(x**2*y + y, variables=[x])'],
    'simplify': ['simplify((x + 1)**2 - x**2 - 2*x, max_states=50, max_candidates=16, patience=10)', 'simplify(1/x + 1/y, estimate=lambda e: 0.0)'],
    'compile_expressions': ["fn = compile_expressions([x**2 + 1], [x], flags=('-O1',))\nfn"],
    'cancel': ['cancel((x**2 + 1)/(x + 1))', 'cancel((x**2 + 1)/(x + 1), modulus=2)'],
}
for _e in ENTRIES:
    if _e.name in OPTION_EXAMPLES:
        _e.examples.setdefault("Options", []).extend(OPTION_EXAMPLES[_e.name])
