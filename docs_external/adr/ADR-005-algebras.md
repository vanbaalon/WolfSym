# ADR-005: Algebras with relations

- **Status:** accepted, 23 October 2026
- **Decision:** commutative quotients are normal forms modulo a Gröbner basis over K = ℚ(i)(parameters). Noncommutative algebras are rewriting systems on integer words, with exchange templates for indexed families and Ore generators for operators that act on coefficients. Both live outside the commutative expression kernel.

## Commutative quotients

- Treating every non-generator symbol as a field parameter matches physics use: relations such as g x² − (u + i/2) x + g = 0 are monic after dividing by g.
- Basis polynomials live in one FLINT space with variables (generators, parameters, I) in LEX order. Terms that share a generator monomial are then contiguous, and a polynomial over K is a run of groups.
- Pseudo-division multiplies by leading coefficients in ℚ[parameters, I] and never divides. The final form (numerator over a real parameter denominator, canonicalised by gcd) is unique.
- Leading coefficients are made real, so pseudo-division never multiplies by Gaussian constants.
- Inverses use fraction-free Gauss–Jordan elimination on the multiplication matrix. In a measured case (dimension 9 over ℚ(i)(a, b)) the rational-function elimination took 11 s and an ansatz-and-solve inverse in Mathematica took more than 300 s.
- Branch selection uses the explicit root for quadratics, the common physics case. Other degrees use Newton iteration on truncated series.
- Series of ring elements on a branch are certified with a symbolic remainder δ. This avoids guessing how many extra terms cancellations consume.

## Noncommutative algebras

- Elements are separate objects (`NCElement`), not expression nodes, because the expression kernel's `Mul` is commutative. Words are vectors of integer generator ids, and terms are kept sorted by word.
- Interchange uses the variadic head `ncmul` inside ordinary expressions. FacetIR prints it as a call, and Mathematica reads and writes it as `NonCommutativeMultiply` (`**`).
- Concrete relations become word rules matched by an Aho–Corasick automaton.
- Indexed families (Virasoro, oscillator modes, Kac–Moody currents) cannot be listed rule by rule. They become exchange templates `X Y → λ Y X + R` with pattern labels, instantiated on first use and cached per pair.
- Ore generators (shift S, derivation D) move coefficients with σ and δ, which keeps difference and differential operators with rational coefficients in normal form. This is the representation the Baxter and QSC equations need.
- Reduction always rewrites the largest pending word first, so like terms are combined before they are rewritten again.
- Confluence is checked on critical overlaps, with a label window for families, and a bounded completion can add rules. The check is a test, not a proof, for infinite families.

## Consequences

- Normal forms are unique when the system is confluent; the confluence check reports when it is not.
- Large Gröbner bases are outside the target (V1 §5.5): Buchberger with the standard criteria is enough for triangular and small systems.
- Coefficients that are rational functions are canonicalised with `together` after each operation. Purely numeric algebras use exact ℚ(i) arithmetic directly.
