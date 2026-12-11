# Scripts: associations, modular linear algebra, notebook compatibility

Script functions behind Mathematica constructs that converted notebooks use: associations (`<|k -> v|>`),
`MatrixRank`/`NullSpace`/`RowReduce`/`LinearSolve` with `Modulus -> p`, `O[x]^n` series arithmetic,
`BernoulliB`, `CoefficientRules`, tensor helpers (`Transpose[t, perm]`, `Reverse[t, levels]`, `ReplacePart`) and
integer relations. The Mathematica converter (`WolfSymb[...]` in the Mathematica package, `wolfsymb convert`)
writes these calls; they can also be used directly in `.ws` scripts.

Conventions.
- Associations keep insertion order; keys compare structurally (`{1, 0}` and `{1, 0}` are one key). A missing key
  gives `Missing["KeyAbsent", k]`; `a(k) := v` style updates come from Mathematica's `a[k] = v`.
- Modular linear algebra is exact over GF(p) for a prime p < 2^63 (FLINT `nmod_mat`, in C++). Entries may be
  rationals; a denominator divisible by p is an error. Results are integers in 0 .. p - 1.
- A truncated series times an exact factor keeps its relative precision (`(1 + x + O[x]^3) x^-2 x^2` is still
  known through x^2).

## Associations

- [`association`](association.md) — the association <|k1 -> v1, ...|>.
- [`lookup`](lookup.md) — the value of key in the association a (Missing["KeyAbsent", key] if absent).
- [`keyWrap`](keyWrap.md) — k as one key in lookup (Mathematica Key[k]); a list k is not a list of keys.
- [`associationThread`](associationThread.md) — the association k_i -> v_i.
- [`keyValueMap`](keyValueMap.md) — the list {f(k1, v1), f(k2, v2), ...}.
- [`keyExistsQ`](keyExistsQ.md) — true when k is a key of a.
- [`keySelect`](keySelect.md) — the association of the entries whose key satisfies crit.
- [`keys`](keys.md) — the keys of an association (or of a list of rules), in order.
- [`values`](values.md) — the values of an association (or of a list of rules), in order.
- [`associationQ`](associationQ.md) — true when e is an association.

## Linear algebra modulo a prime

- [`matrixRankMod`](matrixRankMod.md) — the rank of the matrix m over GF(p), p a prime < 2^63.
- [`nullSpaceMod`](nullSpaceMod.md) — a basis of the right null space of m over GF(p), as rows.
- [`rowReduceMod`](rowReduceMod.md) — the reduced row echelon form of m over GF(p).
- [`linearSolveMod`](linearSolveMod.md) — a solution x of m.x = b over GF(p) (free unknowns 0).
- [`arrayRules`](arrayRules.md) — the rules {i, j, ...} -> value of the non-zero entries, then {_, _, ...} -> 0.

## Series and polynomials

- [`bigO`](bigO.md) — the zero series O(x^n) (Mathematica O[x]^n); adding it truncates a series.
- [`seriesCoefficientAt`](seriesCoefficientAt.md) — the coefficient of (x - x0)^n in the truncated series s.
- [`headOf`](headOf.md) — the Mathematica head of e: Plus, Times, Power, List, Integer, Rational, SeriesData, ...
- [`bernoulliB`](bernoulliB.md) — the Bernoulli number B_n (B_1 = -1/2).
- [`coefficientRules`](coefficientRules.md) — the rules {e1, ..., ek} -> coefficient of the monomials of p.

## Lists and tensors

- [`replacePart`](replacePart.md) — l with its part i replaced (i an index, {i, j} or {{i, j}, ...}).
- [`unitVector`](unitVector.md) — the n-vector with 1 at position k.
- [`deleteDuplicatesBy`](deleteDuplicatesBy.md) — l without the elements whose f-value appeared earlier.
- [`extract`](extract.md) — the part l[[i, j]].
- [`rotateLeft`](rotateLeft.md) — l cycled one place left.
- [`rotateRight`](rotateRight.md) — l cycled one place right.
- [`takeWhile`](takeWhile.md) — the longest initial run of elements satisfying crit.
- [`lengthWhile`](lengthWhile.md) — the length of the initial run of elements satisfying crit.
- [`arrayDepth`](arrayDepth.md) — the number of levels of the full rectangular array t (0 for a non-list).
- [`arrayQ`](arrayQ.md) — true when t is a full rectangular nested list.
- [`partAt`](partAt.md) — the part l[[i, j, ...]] with the indices given as a list.

## Numbers, tests and evaluation

- [`findIntegerNullVector`](findIntegerNullVector.md) — integers a, not all 0, with a.x = 0 to the precision of x.
- [`hermiteDecomposition`](hermiteDecomposition.md) — {U, H}: the Hermite normal form H of the integer matrix m and a unimodular U with U.m == H.
- [`trueQ`](trueQ.md) — true when e is provably true; an undecided equation or a symbol is false.
- [`timed`](timed.md) — {seconds, value of e} (wall-clock).
- [`seqLam`](seqLam.md) — a pure function of any number of arguments: slotSeq is their list, s1, s2, ... the single arguments.
- [`mmaPrint`](mmaPrint.md) — prints the values side by side on one line and returns nothing.

## Expression size

- [`leafCount`](leafCount.md) — the number of atoms and heads of the FullForm of e.
- [`byteCount`](byteCount.md) — the bytes of e in WolfSymb's binary form (serialize), a size measure.
- [`expressionSize`](expressionSize.md) — <|"LeafCount", "ByteCount", "TextLength"|>: three sizes of e, to watch intermediate swell.
- [`stringLength`](stringLength.md) — the number of characters of the string s.
