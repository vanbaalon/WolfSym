"""Reference sources: associations, linear algebra modulo a prime and the other Mathematica-compatible script
functions that converted notebooks need (wolfsymb/mmacompat.py; requested for the A3 bootstrap, 2026-12-10)."""

from build_reference import entry

G = ["script-notebook-compat"]

M = "wolfsymb.script"


def E(name, usage, aliases, details, examples, related=(), **kw):
    return entry(name, usage, module=M, aliases=list(aliases), details=details, examples=examples,
                 related=list(related), guides=G, **kw)


GUIDE = dict(
    name="script-notebook-compat",
    title="Scripts: associations, modular linear algebra, notebook compatibility",
    summary="""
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
""",
    sections=[
        ("Associations", ["association", "lookup", "keyWrap", "associationThread", "keyValueMap", "keyExistsQ",
                          "keySelect", "keys", "values", "associationQ"]),
        ("Linear algebra modulo a prime", ["matrixRankMod", "nullSpaceMod", "rowReduceMod", "linearSolveMod",
                                           "arrayRules"]),
        ("Series and polynomials", ["bigO", "seriesCoefficientAt", "headOf", "bernoulliB", "coefficientRules"]),
        ("Lists and tensors", ["replacePart", "unitVector", "deleteDuplicatesBy", "extract", "rotateLeft",
                               "rotateRight", "takeWhile", "lengthWhile", "arrayDepth", "arrayQ", "partAt"]),
        ("Numbers, tests and evaluation", ["findIntegerNullVector", "hermiteDecomposition", "trueQ", "timed",
                                           "seqLam", "mmaPrint"]),
        ("Expression size", ["leafCount", "byteCount", "expressionSize", "stringLength"]),
    ],
)

_A = "%ws\na := association(x -> 1, y -> 2)\n"

ENTRIES = [
    # ------------------------------------------------------------------ associations
    E("association", [("association(k1 -> v1, k2 -> v2, ...)", "the association <|k1 -> v1, ...|>."),
                      ("association({rules})", "the association of a list of rules.")],
      ["Association"],
      ["Mathematica: `Association[...]` and the literal `<|...|>`. Later values of a repeated key replace earlier "
       "ones; the key keeps its first position.",
       "Keys may be numbers, symbols, expressions, strings or lists; they compare structurally.",
       "`a(k)` (Mathematica `a[k]`) looks a key up; `map(f, a)` maps the values; `normal(a)` is the list of rules; "
       "`length(a)` counts the keys; a number times an association scales the values."],
      {"Basic examples": [_A + "a\na(y)\nassociation({p -> 1, p -> 2})"],
       "Scope": [_A + "map(v |-> v^2, a)\nnormal(3 a)\nlength(a)"]},
      related=["lookup", "associationThread", "keys", "values"]),
    E("lookup", [("lookup(a, key)", "the value of key in the association a (Missing[\"KeyAbsent\", key] if absent)."),
                 ("lookup(a, key, default)", "default when the key is absent."),
                 ("lookup(a, {k1, k2, ...}, default)", "the list of values of several keys.")],
      ["Lookup"],
      ["Mathematica: `Lookup[assoc, key, default]`. A list is read as several keys; wrap a list key as "
       "`keyWrap({1, 0})` (Mathematica `Key[{1, 0}]`). A list of rules is accepted in place of an association."],
      {"Basic examples": [_A + "lookup(a, x)\nlookup(a, z, 0)\nlookup(a, {x, z}, 0)"],
       "Scope": ["%ws\nlookup(association({1, 0} -> 3), keyWrap({1, 0}))"]},
      related=["association", "keyWrap", "keyExistsQ"]),
    E("keyWrap", [("keyWrap(k)", "k as one key in lookup (Mathematica Key[k]); a list k is not a list of keys.")],
      ["Key"],
      ["Mathematica: `Key[k]`. Needed only for list keys such as exponent vectors from `coefficientRules`."],
      {"Basic examples": ["%ws\nlookup(association({2, 0} -> 7), keyWrap({2, 0}), 0)"]},
      related=["lookup", "coefficientRules"]),
    E("associationThread", [("associationThread(keys, values)", "the association k_i -> v_i."),
                            ("associationThread(keys -> values)", "the same.")],
      ["AssociationThread"],
      ["Mathematica: `AssociationThread`. The two lists must have the same length."],
      {"Basic examples": ["%ws\nassociationThread({p, q}, {1, 2})\nassociationThread({u, v} -> {3, 4})"]},
      related=["association"]),
    E("keyValueMap", [("keyValueMap(f, a)", "the list {f(k1, v1), f(k2, v2), ...}.")],
      ["KeyValueMap"],
      ["Mathematica: `KeyValueMap[f, assoc]`; f takes two arguments."],
      {"Basic examples": [_A + "keyValueMap((k, v) |-> k^v, a)"]},
      related=["association", "map"]),
    E("keyExistsQ", [("keyExistsQ(a, k)", "true when k is a key of a.")],
      ["KeyExistsQ"],
      ["Mathematica: `KeyExistsQ[assoc, key]`."],
      {"Basic examples": [_A + "keyExistsQ(a, x)\nkeyExistsQ(a, z)"]},
      related=["lookup"]),
    E("keySelect", [("keySelect(a, crit)", "the association of the entries whose key satisfies crit.")],
      ["KeySelect"],
      ["Mathematica: `KeySelect[assoc, crit]`."],
      {"Basic examples": [_A + "keySelect(a, k |-> k = x)"]},
      related=["select", "association"]),
    E("keys", [("keys(a)", "the keys of an association (or of a list of rules), in order.")],
      ["Keys"],
      ["Mathematica: `Keys[assoc]`."],
      {"Basic examples": [_A + "keys(a)\nkeys({p -> 1, q -> 2})"]},
      related=["values", "association"]),
    E("values", [("values(a)", "the values of an association (or of a list of rules), in order.")],
      ["Values"],
      ["Mathematica: `Values[assoc]`."],
      {"Basic examples": [_A + "values(a)"]},
      related=["keys", "association"]),
    E("associationQ", [("associationQ(e)", "true when e is an association.")],
      ["AssociationQ"],
      ["Mathematica: `AssociationQ[e]`."],
      {"Basic examples": [_A + "associationQ(a)\nassociationQ({x -> 1})"]},
      related=["association"]),
    # ------------------------------------------------------------------ modular linear algebra
    E("matrixRankMod", [("matrixRankMod(m, p)", "the rank of the matrix m over GF(p), p a prime < 2^63.")],
      [],
      ["Mathematica: `MatrixRank[m, Modulus -> p]`. m is a list of rows or a SparseArray; entries are rationals "
       "(a/b is a b^-1 mod p; a denominator divisible by p is an error). Composite moduli are refused.",
       "Computed in C++ (FLINT nmod_mat, dense); a 9270 x 1552 system takes about a second."],
      {"Basic examples": ["%ws\nmatrixRankMod({{1, 2}, {2, 4}}, 7)\nmatrixRankMod({{1/2, 1}, {1, 3}}, 7)"],
       "Scope": ["%ws\nmatrixRankMod(sparseArray({{1, 1} -> 1, {2, 2} -> 5}, {3, 3}), 5)"]},
      related=["nullSpaceMod", "rowReduceMod", "linearSolveMod"]),
    E("nullSpaceMod", [("nullSpaceMod(m, p)", "a basis of the right null space of m over GF(p), as rows.")],
      [],
      ["Mathematica: `NullSpace[m, Modulus -> p]`. One vector per free column of the reduced row echelon form, "
       "with 1 in that column; the last free column comes first (Mathematica's order). Entries are in 0 .. p - 1."],
      {"Basic examples": ["%ws\nnullSpaceMod({{1, 2, 3}}, 7)\nnullSpaceMod({{1, 2}, {2, 4}}, 7)"]},
      related=["matrixRankMod"]),
    E("rowReduceMod", [("rowReduceMod(m, p)", "the reduced row echelon form of m over GF(p).")],
      [],
      ["Mathematica: `RowReduce[m, Modulus -> p]`; entries in 0 .. p - 1."],
      {"Basic examples": ["%ws\nrowReduceMod({{2, 4, 1}, {1, 2, 5}}, 7)"]},
      related=["matrixRankMod"]),
    E("linearSolveMod", [("linearSolveMod(m, b, p)", "a solution x of m.x = b over GF(p) (free unknowns 0).")],
      [],
      ["Mathematica: `LinearSolve[m, b, Modulus -> p]`; b is a vector or a matrix of right-hand sides. An "
       "inconsistent system raises E_UNSUPPORTED_DOMAIN."],
      {"Basic examples": ["%ws\nlinearSolveMod({{1, 2}, {3, 4}}, {1, 1}, 7)\nlinearSolveMod({{1, 2}, {2, 4}}, {1, 2}, 7)"]},
      related=["matrixRankMod"]),
    E("arrayRules", [("arrayRules(a)", "the rules {i, j, ...} -> value of the non-zero entries, then {_, _, ...} -> 0."),
                     ("arrayRules(a, d)", "the entries different from d.")],
      ["ArrayRules"],
      ["Mathematica: `ArrayRules[array]` for nested lists and SparseArray; positions are 1-based, in row-major "
       "order."],
      {"Basic examples": ["%ws\narrayRules({{0, 2}, {3, 0}})\narrayRules(sparseArray({{1, 2} -> 3}, {2, 2}))"]},
      related=["matrixRankMod"]),
    # ------------------------------------------------------------------ series and polynomials
    E("bigO", [("bigO(x, n)", "the zero series O(x^n) (Mathematica O[x]^n); adding it truncates a series."),
               ("bigO(x, n, x0)", "O((x - x0)^n).")],
      ["O"],
      ["Mathematica: `O[x]^n` and `O[x, x0]^n`. Arithmetic with truncated series follows Mathematica: "
       "`(1 + x + O[x]^3)^2`, products with exact factors (keeping the relative precision), and exp, log, sqrt, "
       "sin, cos, sinh, cosh of a series without a pole (log and sqrt need a non-zero constant term)."],
      {"Basic examples": ["%ws\nnormal((1 + x + bigO(x, 3))^2)\nnormal(exp(x + bigO(x, 4)))\nnormal(log(1 + x + bigO(x, 3)))"]},
      related=["seriesCoefficientAt", "normal"]),
    E("seriesCoefficientAt", [("seriesCoefficientAt(s, n)", "the coefficient of (x - x0)^n in the truncated series s.")],
      [],
      ["Mathematica: `SeriesCoefficient[series, n]` (the form with a SeriesData argument). At or beyond the order "
       "of s the result is Indeterminate."],
      {"Basic examples": ["%ws\ns := series[x -> 0](exp(x)) @ need(order(3))\nseriesCoefficientAt(s, 2)\nseriesCoefficientAt(s, 4)"]},
      related=["bigO", "seriesCoefficient"]),
    E("headOf", [("headOf(e)", "the Mathematica head of e: Plus, Times, Power, List, Integer, Rational, SeriesData, ...")],
      ["Head"],
      ["Mathematica: `Head[e]` for the values a script handles (sums, products, calls, lists, rules, series, "
       "associations, numbers, strings)."],
      {"Basic examples": ["%ws\nheadOf(x + y)\nheadOf({1})\nheadOf(1/2)\nheadOf(sin(x))"]},
      related=["headQ"]),
    E("bernoulliB", [("bernoulliB(n)", "the Bernoulli number B_n (B_1 = -1/2)."),
                     ("bernoulliB(n, x)", "the Bernoulli polynomial B_n(x), expanded.")],
      ["BernoulliB"],
      ["Mathematica: `BernoulliB[n]` and `BernoulliB[n, x]` for integers n >= 0 (FLINT, in C++); a symbolic n "
       "stays `BernoulliB[n]`."],
      {"Basic examples": ["%ws\nbernoulliB(4)\nbernoulliB(1)\nbernoulliB(3, t)"]},
      related=["zeta"]),
    E("coefficientRules", [("coefficientRules(p, {x1, ..., xk})", "the rules {e1, ..., ek} -> coefficient of the monomials of p."),
                           ("coefficientRules(p, vars, order)", "in the monomial order \"Lexicographic\", "
                            "\"DegreeLexicographic\" or \"DegreeReverseLexicographic\".")],
      ["CoefficientRules"],
      ["Mathematica: `CoefficientRules[poly, vars]`; p is expanded first; the default order is decreasing "
       "lexicographic. Coefficients may contain other symbols. Negative or fractional exponents are an error."],
      {"Basic examples": ["%ws\ncoefficientRules(x^2 y + 3 x + 5, {x, y})\ncoefficientRules(a x^2 + b, {x})"]},
      related=["coefficientList", "keyWrap"]),
    # ------------------------------------------------------------------ lists and tensors
    E("replacePart", [("replacePart(l, i -> new)", "l with its part i replaced (i an index, {i, j} or {{i, j}, ...})."),
                      ("replacePart(l, {rules})", "several replacements.")],
      ["ReplacePart"],
      ["Mathematica: `ReplacePart[list, pos -> new]` on nested lists; negative indices count from the end."],
      {"Basic examples": ["%ws\nreplacePart({0, 0, 0}, 2 -> 1)\nreplacePart({{0, 0}, {0, 0}}, {1, 2} -> 1)\nreplacePart({{0, 0}, {0, 0}}, {{1, 1}, {2, 2}} -> 1)"]},
      related=["part", "mapAt"]),
    E("unitVector", [("unitVector(n, k)", "the n-vector with 1 at position k."), ("unitVector(k)", "unitVector(2, k).")],
      ["UnitVector"],
      ["Mathematica: `UnitVector[n, k]`."],
      {"Basic examples": ["%ws\nunitVector(3, 2)\nunitVector(1)"]},
      related=["identity"]),
    E("deleteDuplicatesBy", [("deleteDuplicatesBy(l, f)", "l without the elements whose f-value appeared earlier.")],
      ["DeleteDuplicatesBy"],
      ["Mathematica: `DeleteDuplicatesBy[list, f]`; the first element of each class is kept."],
      {"Basic examples": ["%ws\ndeleteDuplicatesBy({1, 2, 3, 4}, k |-> mod(k, 2))"]},
      related=["deleteDuplicates"]),
    E("extract", [("extract(l, {i, j})", "the part l[[i, j]]."), ("extract(l, {{i, j}, ...})", "the list of several parts.")],
      ["Extract"],
      ["Mathematica: `Extract[expr, pos]` for lists."],
      {"Basic examples": ["%ws\nextract({{p, q}, {r, s}}, {{1, 2}, {2, 1}})\nextract({{p, q}, {r, s}}, {2, 2})"]},
      related=["part", "partAt"]),
    E("rotateLeft", [("rotateLeft(l)", "l cycled one place left."), ("rotateLeft(l, n)", "n places left.")],
      ["RotateLeft"],
      ["Mathematica: `RotateLeft[list, n]` (top level)."],
      {"Basic examples": ["%ws\nrotateLeft({1, 2, 3})\nrotateLeft({1, 2, 3}, 2)"]},
      related=["rotateRight"]),
    E("rotateRight", [("rotateRight(l)", "l cycled one place right."), ("rotateRight(l, n)", "n places right.")],
      ["RotateRight"],
      ["Mathematica: `RotateRight[list, n]` (top level)."],
      {"Basic examples": ["%ws\nrotateRight({1, 2, 3})"]},
      related=["rotateLeft"]),
    E("takeWhile", [("takeWhile(l, crit)", "the longest initial run of elements satisfying crit.")],
      ["TakeWhile"],
      ["Mathematica: `TakeWhile[list, crit]`."],
      {"Basic examples": ["%ws\ntakeWhile({0, 0, 1, 0}, k |-> k = 0)"]},
      related=["lengthWhile", "select"]),
    E("lengthWhile", [("lengthWhile(l, crit)", "the length of the initial run of elements satisfying crit.")],
      ["LengthWhile"],
      ["Mathematica: `LengthWhile[list, crit]`."],
      {"Basic examples": ["%ws\nlengthWhile({0, 0, 1, 0}, k |-> k = 0)"]},
      related=["takeWhile"]),
    E("arrayDepth", [("arrayDepth(t)", "the number of levels of the full rectangular array t (0 for a non-list).")],
      ["ArrayDepth"],
      ["Mathematica: `ArrayDepth[expr]` for nested lists."],
      {"Basic examples": ["%ws\narrayDepth({{1, 2}, {3, 4}})\narrayDepth(constantArray(0, {2, 2, 2}))\narrayDepth({{1}, 2})"]},
      related=["arrayQ", "dimensions"]),
    E("arrayQ", [("arrayQ(t)", "true when t is a full rectangular nested list.")],
      ["ArrayQ"],
      ["Mathematica: `ArrayQ[expr]` (one argument)."],
      {"Basic examples": ["%ws\narrayQ({{1, 2}, {3, 4}})\narrayQ({{1, 2}, {3}})"]},
      related=["arrayDepth"]),
    E("partAt", [("partAt(l, {i, j, ...})", "the part l[[i, j, ...]] with the indices given as a list.")],
      [],
      ["Mathematica: `l[[Sequence @@ idx]]` (the converter writes partAt)."],
      {"Basic examples": ["%ws\npartAt({{1, 2}, {3, 4}}, {2, 1})"]},
      related=["part", "extract"]),
    # ------------------------------------------------------------------ numbers, tests, evaluation
    E("findIntegerNullVector", [("findIntegerNullVector({x1, ..., xn})", "integers a, not all 0, with a.x = 0 to the precision of x."),
                                ("findIntegerNullVector(xs, d)", "only a vector of Euclidean norm at most d.")],
      ["FindIntegerNullVector"],
      ["Mathematica: `FindIntegerNullVector[list]`. The relation is found by LLL (FLINT, in C++) on the lattice "
       "scaled by 10^(digits - 2); numerical values carry their precision, exact values are evaluated to 60 "
       "digits. The result is primitive and its last non-zero entry is positive. No relation raises "
       "E_UNSUPPORTED_DOMAIN."],
      {"Basic examples": ["%ws\nfindIntegerNullVector({sqrt(2), sqrt(8)})\nfindIntegerNullVector({zeta(3), 1/3 zeta(3) + 2 pi^2, pi^2})"]},
      related=["rationalize"]),
    E("trueQ", [("trueQ(e)", "true when e is provably true; an undecided equation or a symbol is false.")],
      ["TrueQ"],
      ["Mathematica: `TrueQ[expr]`."],
      {"Basic examples": ["%ws\ntrueQ(1 = 1)\ntrueQ(x = y)\ntrueQ(q)"]},
      related=["memberQ"]),
    E("timed", [("timed(e)", "{seconds, value of e} (wall-clock).")],
      ["AbsoluteTiming", "Timing"],
      ["Mathematica: `AbsoluteTiming[expr]` and `Timing[expr]` (both measure wall-clock time here). The seconds "
       "are an exact rational to the microsecond."],
      {"Basic examples": ["%ws\nlast(timed(1 + 1))\nlength(timed(x))"]},
      related=[]),
    E("seqLam", [("seqLam(body)", "a pure function of any number of arguments: slotSeq is their list, s1, s2, ... "
                  "the single arguments.")],
      ["SlotSequence"],
      ["The converter writes Mathematica's `f[{##}] &` as `seqLam(f(slotSeq))`; `{a, ##}` becomes a join and "
       "`f[##]` an application to the list."],
      {"Basic examples": ["%ws\ng := seqLam(total(slotSeq))\ng(1, 2, 3)\narray(seqLam(slotSeq), {2, 2})"]},
      related=["array", "apply"]),
    E("hermiteDecomposition", [("hermiteDecomposition(m)", "{U, H}: the Hermite normal form H of the integer matrix m and a unimodular U with U.m == H.")],
      ["HermiteDecomposition"],
      ["Mathematica: `HermiteDecomposition[m]`. H is unique (nonzero rows first, positive pivots, entries above a "
       "pivot in [0, pivot)) and agreed with Mathematica 15 on all 53 test matrices. U is not unique: it satisfied "
       "U.m == H with det U = +-1 everywhere and equalled Mathematica's U in 23 of 53 cases.",
       "C++ on FLINT: H by Pernet-Stein; U from the transform of m restricted to H's pivot columns, so rank-deficient "
       "matrices stay fast. A 390 x 80 matrix takes 0.2 s (Mathematica 15: 1.1-1.3 s); its U entries can be "
       "about twice as long as Mathematica's.",
       "Python: `hermite_decomposition(m)` and `hermite_normal_form(m)` (H only, about twice as fast)."],
      {"Basic examples": ["%ws\nhermiteDecomposition({{2, 4, 4}, {-6, 6, 12}, {10, -4, -16}})",
                          "%ws\nm := {{1, 2}, {3, 4}, {5, 6}}\nr := hermiteDecomposition(m)\ndot(first(r), m)\nlast(r)"]},
      related=["lattice_reduce", "hermite_decomposition", "findIntegerNullVector"]),
    E("mmaPrint", [("mmaPrint(a, b, ...)", "prints the values side by side on one line and returns nothing.")],
      ["Print"],
      ["Mathematica: `Print[a, b, ...]`; the converter writes `Print` so. `show` prints one value per line."],
      {"Basic examples": ["%ws\nmmaPrint(\"step \", 3, \" of \", x^2)"]},
      related=["show"]),
    # ------------------------------------------------------------------ expression size
    E("leafCount", [("leafCount(e)", "the number of atoms and heads of the FullForm of e.")],
      ["LeafCount"],
      ["Mathematica: `LeafCount[e]`, counted on the FullForm WolfSymb gives (1/2 is Rational[1, 2]: 3; -x is "
       "Times[-1, x]: 3), so it agrees with Mathematica for the same expression. Decimals are exact rationals in "
       "converted input, so `LeafCount[1.5 x]` is 5 (Mathematica: 3)."],
      {"Basic examples": ["%ws\nleafCount(1 + x)\nleafCount(expand((a + b)^5))"]},
      related=["byteCount", "expressionSize"]),
    E("byteCount", [("byteCount(e)", "the bytes of e in WolfSymb's binary form (serialize), a size measure.")],
      ["ByteCount"],
      ["Mathematica: `ByteCount[e]` counts Mathematica's own memory layout and gives other numbers; use both to "
       "compare sizes within one system. Shared subexpressions are stored once."],
      {"Basic examples": ["%ws\nbyteCount(expand((a + b)^5))"]},
      related=["leafCount", "expressionSize", "serialize"]),
    E("expressionSize", [("expressionSize(e)", "<|\"LeafCount\", \"ByteCount\", \"TextLength\"|>: three sizes "
                                               "of e, to watch intermediate swell.")],
      ["ExpressionSize"],
      ["`TextLength` is the length of e's Mathematica InputForm. In Mathematica, through the package: "
       "`WolfSymb[\"ExpressionSize[e]\"]`."],
      {"Basic examples": ["%ws\nexpressionSize(expand((a + b)^5))"]},
      related=["leafCount", "byteCount"]),
    E("stringLength", [("stringLength(s)", "the number of characters of the string s.")],
      ["StringLength"],
      ["Mathematica: `StringLength[s]`."],
      {"Basic examples": ["%ws\nstringLength(\"abc\")"]},
      related=["toString", "stringJoin"]),
]
