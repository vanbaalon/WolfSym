# ADR-003: The L0 normal form

- **Status:** accepted, 22 October 2026
- **Decision:** constructors apply the L0 rules in `docs_external/semantics.md` §4 and nothing more.

## Choices and why

1. **Products never distribute; sums flatten numeric multiples of sums.** Distributing `2*(x + y)` inside the product constructor made results depend on grouping: `(2*(x-1))*(x+1)` and `2*((x-1)*(x+1))` came out different (found by the factorisation tests). With this rule a product depends only on the multiset of its factors and a sum only on the multiset of its terms, while `x + y - (x + y)` still reduces to 0.
2. **Only principal-branch identities.** `x^a x^b = x^(a+b)` and `(x^a)^n = x^(an)` for integer n are always valid. `(x^2)^(1/2) = x` is not, and is never applied.
3. **Canonical radicals** (prime factorisation, exponents in (0, 1), negative bases through `(−1)^r`) make equal algebraic numbers structurally equal in the common cases, for example `sqrt(2)*sqrt(3) == sqrt(6)` and `sqrt(-1) == I`.
4. **Odd and even functions and `log` of rationals** are normalised with a sign convention that negation always flips. Mathematica applies the same identities; adding them took the differential test suite from 196 to 200 exact agreements out of 200.
5. **Graded term order, highest degree first**, so expanded polynomials read naturally and match FacetIR's own examples (`x + 1` is `(+ x 1)`).
6. **e is `exp(1)`**, because FacetIR has no `E` constant. An internal base key lets products combine exponentials; it never appears in results.

## Rejected

- Automatic expansion or cancellation (it is expensive and unpredictable; use `expand` and `together`).
- Trigonometric or logarithmic expansion such as `log(6) = log(2) + log(3)` (not cheap, and not always wanted).
