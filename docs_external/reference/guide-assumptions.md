# Assumptions and conditional calculation

Conservative real/complex, sign, integer and rational-interval facts. Unknown inference stays unknown; unsupported conditions are retained. No general quantifier elimination.

## Facts and scopes

- [`Assumptions`](Assumptions.md) — an immutable conjunction of predicates, native strings or other fact sets.
- [`assuming`](assuming.md) — script form: evaluate and refine the body under scoped facts.
- [`assume`](assume.md) — adds persistent facts to this interpreter.

## Refinement and search

- [`refine`](refine.md) — applies domain-proved identities without requiring a shorter result.
- [`complex_expand`](complex_expand.md) — expands with real defaults and explicit complex-variable exceptions.
- [`full_simplify`](full_simplify.md) — refines, then searches with the full 400/96/100 profile.
- [`simplify`](simplify.md) — the simplest equal form found by a deterministic best-first search over exact moves at any subexpression.

## Conditional calculations

- [`AssumedSolutions`](AssumedSolutions.md) — returns exact candidates and aligned residual conditions.
- [`solve`](solve.md) — the solutions of a zero-dimensional polynomial system with rational coefficients, as a `Solutions` object.
- [`integrate`](integrate.md) — an antiderivative of f in x (no constant).
