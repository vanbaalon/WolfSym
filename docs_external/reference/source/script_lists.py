"""Reference sources: the list and structure library of .ws scripts."""

from build_reference import entry

G = ["script-lists"]

M = "wolfsymb.script"


def E(name, usage, aliases, details, examples, related=(), **kw):
    return entry(name, usage, module=M, aliases=list(aliases), details=details, examples=examples,
                 related=list(related), guides=G, **kw)


GUIDE = dict(
    name="script-lists",
    title="Scripts: lists and structure",
    summary="""
The list and structure library of `.ws` scripts: the Mathematica-style functions for building, selecting,
transforming and counting lists, and for taking expressions apart. A list is written `{1, 2, 3}`; parts are
1-based (as in Mathematica) and negative indices count from the end. A function argument is a name
(`evenQ`, `f`), a pure function `x |-> x^2` or `(a, b) |-> a + b`, or a user function `f(x) := ...`.

Conventions shared by the whole library.
- Equality is structural: `deleteDuplicates`, `union`, `complement` and `intersection` compare elements with
  `same` equality (`1/2` equals `2/4`; `1` and `x` differ). `cases`, `deleteCases`, `matchQ`, `count`,
  `position`, `memberQ` and `freeQ` accept patterns; a pattern without blanks is a literal compared by
  equality.
- A sum or product is read as a list of its terms or factors in Mathematica's canonical order by `first`,
  `last`, `rest`, `most`, `reverse`, `map`, `join`, `part` and `length`. The result of `rest(a + b + c)` is the
  list `{b, c}`, not `b + c` as in Mathematica; only `map` rebuilds the head (`map(f, a + b)` is `f(a) + f(b)`).
- A pure function body extends over comparisons and logic: `x |-> x > 2` is a predicate and
  `map(t |-> t^2, l)` works. Only `//`, `|>` and `@` end the body; parenthesise a pure function that is
  followed by one of those.
- Inexact numbers are not accepted (`2.5` is an error): write fractions.
""",
    sections=[
        ("Building lists", ["range", "rangeList", "array", "constantArray", "identity", "padLeft", "padRight",
                            "join", "append", "prepend", "riffle", "arrayFlatten", "tuples"]),
        ("Selecting and testing", ["select", "cases", "deleteCases", "delete", "count", "position", "memberQ",
                                   "freeQ", "matchQ", "headQ"]),
        ("Transforming", ["map", "mapApply", "mapAt", "mapThread", "thread", "apply", "applyList", "outer",
                          "fold", "nest", "nestList", "accumulate", "differences", "total", "timesList",
                          "flatten", "partition", "reverse", "sort", "deleteDuplicates", "union", "complement",
                          "intersection", "sow"]),
        ("Combinatorics", ["subsets", "permutations", "integerPartitions", "tuples"]),
        ("Parts and heads", ["part", "first", "last", "rest", "most", "take", "drop", "length", "dimensions",
                             "span", "lhs", "rhs", "op", "headQ", "listQ"]),
    ],
)

ENTRIES = [
    # ------------------------------------------------------------------ building lists
    E("range", [("range(n)", "the list {1, 2, ..., n}."),
                ("range(a, b)", "the list {a, a + 1, ..., } of the values a + k not above b."),
                ("range(a, b, step)", "the list {a, a + step, ...} of the values not above b.")],
      ["Range"],
      ["Mathematica: `Range[n]`, `Range[a, b]`, `Range[a, b, step]`. `rangeList` is the same function.",
       "The bounds and the step are exact numbers (integers or fractions, `range(0, 1, 1/4)`); the list is empty "
       "when the first element is already above the bound (`range(0)`, `range(5, 1)`).",
             "A negative step counts down (`range(10, 1, -3)` is `{10, 7, 4, 1}`); a step of 0 is an error."],
      {"Basic examples": ["%ws\nrange(5)\nrange(2, 6)"],
       "Scope": ["%ws\nrange(0, 1, 1/4)\nrange(1/2, 3)\nrange(0)\nrange(10, 1, -3)"],
       "Properties and relations": ["%ws\ntotal(range(100))\ntimesList(range(5))\nmap(k |-> k^2, range(5))"]},
      related=["rangeList", "array", "total"]),

    E("rangeList", [("rangeList(n)", "the list {1, ..., n}; same as `range(n)`."),
                    ("rangeList(a, b)", "the list of the values a, a + 1, ... not above b."),
                    ("rangeList(a, b, step)", "the list of the values a, a + step, ... not above b.")],
      ["Range"],
      ["An alias of `range`, with the same behaviour (including negative steps)."],
      {"Basic examples": ["%ws\nrangeList(4)\nrangeList(3, 7)"],
       "Properties and relations": ["%ws\nrangeList(1, 3, 1/2)\nrangeList(6) = range(6)"]},
      related=["range"]),

    E("array", [("array(f, n)", "the list {f(1), ..., f(n)}."),
                ("array(f, {n1, n2, ...})", "the nested list of f(i1, i2, ...) with each index from 1 to its size.")],
      ["Array"],
      ["Mathematica: `Array[f, n]` and `Array[f, {n1, n2}]`; indices start at 1 and the origin cannot be changed.",
       "`f` is a name or a pure function with one argument per dimension; an unknown name stays symbolic "
       "(`array(f, 3)` is `{f(1), f(2), f(3)}`). A zero size gives the empty list."],
      {"Basic examples": ["%ws\narray(i |-> i^2, 5)\narray(f, 3)"],
       "Scope": ["%ws\narray((i, j) |-> i + j, {2, 3})\narray(f, {2, 2})"],
       "Properties and relations": ["%ws\ndimensions(array((i, j) |-> i j, {3, 4}))"]},
      related=["constantArray", "range", "dimensions"]),

    E("constantArray", [("constantArray(c, n)", "the list of n copies of c."),
                        ("constantArray(c, {n1, n2, ...})", "the nested list of that shape, every entry c.")],
      ["ConstantArray"],
      ["Mathematica: `ConstantArray[c, n]`. The copies are the same expression (lists are not shared mutably), "
       "and a zero size gives `{}`."],
      {"Basic examples": ["%ws\nconstantArray(0, 3)\nconstantArray(a, {2, 3})"],
       "Properties and relations": ["%ws\ndimensions(constantArray(x, {2, 5}))\nconstantArray(x, 0)"]},
      related=["array", "dimensions", "padRight"]),

    E("identity", [("identity(n)", "the n x n identity matrix as a list of rows.")],
      ["IdentityMatrix"],
      ["Mathematica: `IdentityMatrix[n]`. Note that this is not Mathematica's `Identity` function: `identity(3)` is "
       "the 3 x 3 unit matrix and `identity` takes a size, not an expression."],
      {"Basic examples": ["%ws\nidentity(3)"],
       "Properties and relations": ["%ws\ndimensions(identity(4))\nM := {{1, 2}, {3, 4}}\ndot(M, identity(2)) = M"]},
      related=["dimensions", "arrayFlatten", "constantArray"]),

    E("padLeft", [("padLeft(list, n)", "list padded with 0 on the left (or cut, keeping the last n elements) to length n."),
                  ("padLeft(list, n, x)", "the same, padding with x.")],
      ["PadLeft"],
      ["Mathematica: `PadLeft[list, n]` and `PadLeft[list, n, x]` with a scalar padding. A list longer than n is "
       "truncated keeping its last n elements.",
       "Cyclic padding (a list padding) and offsets are not supported: the padding is one element."],
      {"Basic examples": ["%ws\npadLeft({1, 2}, 5)\npadLeft({1, 2}, 5, x)"],
       "Scope": ["%ws\npadLeft({1, 2, 3, 4}, 2)\npadLeft({}, 3)"],
       "Properties and relations": ["%ws\npadLeft({1, 2, 3}, 5) = reverse(padRight(reverse({1, 2, 3}), 5))"]},
      related=["padRight", "take", "constantArray"]),

    E("padRight", [("padRight(list, n)", "list padded with 0 on the right (or cut, keeping the first n elements) to length n."),
                   ("padRight(list, n, x)", "the same, padding with x.")],
      ["PadRight"],
      ["Mathematica: `PadRight[list, n]` and `PadRight[list, n, x]` with a scalar padding. A list longer than n is "
       "truncated keeping its first n elements.",
       "Cyclic padding (a list padding) and offsets are not supported."],
      {"Basic examples": ["%ws\npadRight({1, 2}, 5)\npadRight({1, 2}, 5, x)"],
       "Scope": ["%ws\npadRight({1, 2, 3, 4}, 2)\npadRight({}, 3)"],
       "Properties and relations": ["%ws\nlength(padRight({a}, 7))\npadRight({1, 2}, 4) = join({1, 2}, {0, 0})"]},
      related=["padLeft", "take", "constantArray"]),

    E("join", [("join(l1, l2, ...)", "the concatenation of the lists (any number, including none empty).")],
      ["Join"],
      ["Mathematica: `Join[l1, l2, ...]`. Only the top level is joined; the arguments must be lists "
       "(or sums and products, which are read as lists of their terms: `join(a + b, {1})` is `{a, b, 1}`). "
       "A scalar argument is an error, unlike `append`."],
      {"Basic examples": ["%ws\njoin({1, 2}, {3}, {}, {4, 5})"],
       "Properties and relations": ["%ws\njoin({1, 2}, {{3, 4}})\nlength(join({1, 2, 3}, {4, 5}))\ndrop(join({1, 2}, {3}), 1)"]},
      related=["append", "prepend", "flatten"]),

    E("append", [("append(list, x)", "list with x added as a last element.")],
      ["Append"],
      ["Mathematica: `Append[list, x]`. The list is not changed; x becomes one element even when it is a list "
       "(`append({1, 2}, {3, 4})` is `{1, 2, {3, 4}}`; use `join` to concatenate)."],
      {"Basic examples": ["%ws\nappend({1, 2}, 3)"],
       "Properties and relations": ["%ws\nappend({1, 2}, {3, 4})\njoin({1, 2}, {3, 4})\nlast(append({a, b}, c))"]},
      related=["prepend", "join"]),

    E("prepend", [("prepend(list, x)", "list with x added as a first element.")],
      ["Prepend"],
      ["Mathematica: `Prepend[list, x]`. x becomes a single element even when it is a list."],
      {"Basic examples": ["%ws\nprepend({1, 2}, 0)"],
       "Properties and relations": ["%ws\nprepend({1, 2}, {0})\nrest(prepend({a, b}, c)) = {a, b}"]},
      related=["append", "join", "rest"]),

    E("riffle", [("riffle(list, x)", "list with x inserted between consecutive elements.")],
      ["Riffle"],
      ["Mathematica: `Riffle[list, x]`. A list `x` is inserted as one element; Mathematica's interleaving form "
       "`Riffle[list, {x1, x2, ...}]` is not implemented (the second list is inserted whole between every pair).",
       "A list of fewer than two elements is returned unchanged."],
      {"Basic examples": ["%ws\nriffle({a, b, c}, x)"],
       "Scope": ["%ws\nriffle({a}, x)\nriffle({}, x)\nriffle({1, 2, 3}, 0)"],
       "Properties and relations": ["%ws\nlength(riffle(range(5), 0))"]},
      related=["join", "partition", "stringRiffle"]),

    E("arrayFlatten", [("arrayFlatten(blocks)", "the matrix assembled from a list of rows of matrix blocks.")],
      ["ArrayFlatten"],
      ["Mathematica: `ArrayFlatten[{{A, B}, {C, D}}]`. Each block is a matrix (a list of rows); the blocks of one row "
       "must have the same height, and the result has the rows of the blocks side by side.",
       "A scalar block c (such as `0` for a zero block) is filled with c to the size its block row and block column "
       "give, as in Mathematica; a row or column made only of scalars has no size and is an error."],
      {"Basic examples": ["%ws\narrayFlatten({{{{1, 2}, {3, 4}}, {{5}, {6}}}})"],
       "Scope": ["%ws\narrayFlatten({{{{1, 2}, {3, 4}}, {{5}, {6}}}, {{{7, 8}}, {{9}}}})",
                 "%ws\narrayFlatten({{identity(2), constantArray(0, {2, 1})}, {constantArray(0, {1, 2}), {{5}}}})",
                 "%ws\narrayFlatten({{{{1, 0}, {0, 1}}, 5}, {0, {{1, 0}, {0, 1}}}})"],
       "Properties and relations": ["%ws\ndimensions(arrayFlatten({{identity(2), identity(2)}, {identity(2), identity(2)}}))"]},
      related=["identity", "constantArray", "dimensions"]),

    E("tuples", [("tuples(list, n)", "all lists of n elements chosen from list with repetition, in lexicographic order."),
                 ("tuples({l1, l2, ...})", "the Cartesian product: all lists {x1, x2, ...} with xi taken from li.")],
      ["Tuples"],
      ["Mathematica: `Tuples[list, n]` and `Tuples[{l1, l2, ...}]`. The result has length(list)^n elements "
       "(`tuples(list, 0)` is `{{}}`), ordered by position in the lists, the last one varying fastest."],
      {"Basic examples": ["%ws\ntuples({0, 1}, 3)\ntuples({a, b}, 2)"],
       "Scope": ["%ws\ntuples({{a, b}, {1, 2, 3}})\ntuples({a, b}, 0)"],
       "Properties and relations": ["%ws\nlength(tuples(range(3), 4))\ntotal(map(t |-> total(t), tuples({0, 1}, 3)))"]},
      related=["permutations", "subsets", "outer"]),

    # ------------------------------------------------------------------ selecting and testing
    E("select", [("select(list, crit)", "the elements e of list with crit(e) true, in order."),
                 ("select(list, crit, n)", "the first n such elements.")],
      ["Select"],
      ["Mathematica: `Select[list, crit]` and `Select[list, crit, n]`. `crit` is a predicate name (`evenQ`, `oddQ`, a "
       "user function) or a pure function returning true or false; a comparison is a valid pure function body, "
       "`x |-> x > 2`.",
       "The first argument must be a list (or a sum or product, read as its terms); `select(3, evenQ)` is an error."],
      {"Basic examples": ["%ws\nselect({1, 2, 3, 4, 5, 6}, evenQ)",
                          "%ws\nselect({1, 2, 3, 4, 5}, x |-> x > 2)"],
       "Scope": ["%ws\nselect({1, 2, 3, 4, 5, 6, 7, 8}, x |-> mod(x, 3) = 0)\nselect({1, 2, 3, 4, 5}, x |-> x > 1, 2)",
                 "%ws\nsmall(x) := x < 3\nselect({5, 1, 4, 2}, small)\nselect({a, 1, b, 2}, x |-> headQ(x, \"Symbol\"))"],
       "Properties and relations": ["%ws\nselect({1, 2, 3, 4}, x |-> x > 5)\nlength(select(range(100), oddQ))"]},
      related=["cases", "deleteCases", "count", "position"]),

    E("cases", [("cases(list, pattern)", "the elements of list that match pattern."),
                ("cases(list, pattern -> rhs)", "rhs evaluated with the pattern variables bound, for each matching element."),
                ("cases(expr, pattern, levels)", "the matching parts of expr at the levels (an integer n for levels 1..n, "
                                                 "or {lo, hi}, hi may be inf), depth first.")],
      ["Cases"],
      ["Mathematica: `Cases[list, pattern]`, `Cases[list, pattern -> rhs]` and `Cases[expr, pattern, levels]`.",
       "Patterns are FacetIR patterns: a named blank `?x`, an anonymous `?_`, a sequence `?a...`, "
       "and a conditional `cond(?n, test)` such as `cond(?n, headQ(n, \"Integer\"))`. A literal matches by "
       "equality (`cases({1, a, 2}, 2)` is `{2}`).",
       "The rule form is written with `->` or `|->`: `f(?x) |-> x^2` is a delayed rule whose right side is evaluated "
       "for each match."],
      {"Basic examples": ["%ws\ncases({1, a, 2, f(x), 3}, cond(?n, headQ(n, \"Integer\")))",
                          "%ws\ncases({f(1), g(2), f(3)}, f(?x))"],
       "Scope": ["%ws\ncases({f(1), g(2), f(3)}, f(?x) -> x^2)\ncases({f(1), g(2), f(3)}, f(?x) |-> x^2)",
                 "%ws\ncases({G(1, 2), H(3), {G(4)}}, G(?a...))\ncases({G(1, 2), H(3), {G(4)}}, G(?a...), {1, inf})"],
       "Properties and relations": ["%ws\ncases({1, a, 2}, 2)\nlength(cases({f(1), g(2), f(3)}, f(?_)))"]},
      related=["deleteCases", "matchQ", "select", "headQ"]),

    E("deleteCases", [("deleteCases(list, pattern)", "the elements of list that do not match pattern.")],
      ["DeleteCases"],
      ["Mathematica: `DeleteCases[list, pattern]` at level 1 only. The pattern language is that of `cases` "
       "(`?x`, `?_`, `cond(?n, test)`, literals by equality)."],
      {"Basic examples": ["%ws\ndeleteCases({1, 2, 1, 3}, 1)",
                          "%ws\ndeleteCases({1, a, 2, b}, cond(?n, headQ(n, \"Integer\")))"],
       "Scope": ["%ws\ndeleteCases({f(1), g(2), f(3)}, f(?_))"],
       "Properties and relations": ["%ws\nL := {1, a, 2, f(x), 3}\njoin(cases(L, cond(?n, headQ(n, \"Integer\"))), "
                                    "deleteCases(L, cond(?n, headQ(n, \"Integer\"))))"]},
      related=["cases", "delete", "select"]),

    E("delete", [("delete(list, k)", "list without its k-th element (negative k counts from the end)."),
                 ("delete(list, {{k1}, {k2}, ...})", "list without the elements at those positions.")],
      ["Delete"],
      ["Mathematica: `Delete[list, k]` and `Delete[list, {{k1}, {k2}}]` for a flat list. Positions are 1-based; "
       "the positions are removed at once (they refer to the original list).",
       "A position out of range (including 0) is ignored silently. Deep positions `{i, j}` are not supported."],
      {"Basic examples": ["%ws\ndelete({a, b, c, d}, 2)\ndelete({a, b, c, d}, -1)"],
       "Scope": ["%ws\ndelete({a, b, c, d}, {{1}, {3}})\ndelete({a, b, c}, 5)"],
       "Properties and relations": ["%ws\ndelete({a, b, c, d}, 1) = rest({a, b, c, d})\ndelete({a, b, c, d}, -1) = most({a, b, c, d})"]},
      related=["deleteCases", "drop", "take"]),

    E("count", [("count(list, x)", "the number of elements of list equal to x.")],
      ["Count"],
      ["Mathematica: `Count[list, pattern]`. The second argument is a pattern (see `cases`) or a value compared by "
       "equality; only the elements of level 1 are counted."],
      {"Basic examples": ["%ws\ncount({1, 2, 1, 3, 1}, 1)\ncount({1, 2, 1}, 5)"],
       "Scope": ["%ws\ncount({{1}, {1}, {2}}, {1})\ncount({1/2, 2/4, 3/4}, 1/2)\ncount({1, a, 2, f(x)}, cond(?n, integerQ(n)))\ncount({1, a, 2, f(x)}, f(?_))"],
       "Properties and relations": ["%ws\ncount({a, b, a}, a) = length(position({a, b, a}, a))\n"
                                    "length(cases({1, a, 2, 3}, cond(?n, headQ(n, \"Integer\"))))"]},
      related=["position", "memberQ", "cases"]),

    E("position", [("position(expr, p)", "the list of the positions {k1, k2, ...} of the parts of expr that match p (a value or a pattern), at every level.")],
      ["Position"],
      ["Mathematica: `Position[expr, pattern]`. Every level is searched, children before their parents (Mathematica's "
       "order), and p may be a pattern as for `cases`; a value is compared by equality. Each position is a list of "
       "indices, 1-based: `position({{1, 2}, {3, 1}}, 1)` is `{{1, 1}, {2, 2}}`. A missing p gives `{}`."],
      {"Basic examples": ["%ws\nposition({a, b, a, c, a}, a)"],
       "Scope": ["%ws\nposition({f(a), g(b)}, f(a))\nposition({1, 2}, 9)\nposition({{1, 2}, {3, 1}}, 1)\nposition({f(1), g(2), {f(3)}}, f(?x))"],
       "Properties and relations": ["%ws\nL := {a, b, a, c}\nmap(p |-> part(L, first(p)), position(L, a))"]},
      related=["count", "memberQ", "part"]),

    E("memberQ", [("memberQ(list, x)", "true when x equals one of the elements of list.")],
      ["MemberQ"],
      ["Mathematica: `MemberQ[list, pattern]`. x is a pattern (see `cases`) or a value compared by equality with the "
       "top-level elements. A sum or product is searched as its list of terms or factors."],
      {"Basic examples": ["%ws\nmemberQ({1, 2, 3}, 2)\nmemberQ({1, 2, 3}, 5)"],
       "Scope": ["%ws\nmemberQ({{1, 2}}, {1, 2})\nmemberQ({{1, 2}}, 1)\nmemberQ(a + b, a)\nmemberQ({1, a}, cond(?n, integerQ(n)))"],
       "Properties and relations": ["%ws\nmemberQ({1, 2, 3}, 2) = (count({1, 2, 3}, 2) > 0)"]},
      related=["freeQ", "count", "position"]),

    E("freeQ", [("freeQ(expr, p)", "true when no part of expr, at any level, matches p (a symbol, a value or a pattern).")],
      ["FreeQ"],
      ["Mathematica: `FreeQ[expr, p]`. Every level of expr is searched (`freeQ({a, {b}}, b)` is false), and p may be "
       "a pattern as for `cases`: `freeQ(f(1, g(2)), g(?_))` is false.",
       "Function heads count, as in Mathematica: `freeQ(f(x, y), f)` is false."],
      {"Basic examples": ["%ws\nfreeQ(x^2 + y, z)\nfreeQ(x^2 + y, y)"],
       "Scope": ["%ws\nfreeQ({1, 2, 3}, 4)\nfreeQ({a, {b}}, b)\nfreeQ(f(x, y), y)\nfreeQ(f(1, g(2)), g(?_))"],
       "Properties and relations": ["%ws\nfreeQ({1, 2, 3}, 2) = not(memberQ({1, 2, 3}, 2))"]},
      related=["memberQ", "matchQ", "headQ"]),

    E("matchQ", [("matchQ(expr, pattern)", "true when expr matches pattern.")],
      ["MatchQ"],
      ["Mathematica: `MatchQ[expr, pattern]`. FacetIR patterns: `?x` (named blank), `?_`, `?_...` (any sequence), "
       "`cond(?n, test)` (a blank with a condition). A pattern without blanks is a literal compared by equality. "
       "The whole expression must match: `f(1, 2)` does not match `f(?a)`."],
      {"Basic examples": ["%ws\nmatchQ(f(1, 2), f(?a, ?b))\nmatchQ(f(1, 2), f(?a))"],
       "Scope": ["%ws\nmatchQ(5, cond(?n, headQ(n, \"Integer\")))\nmatchQ(f(1, 2, 3), f(?_...))\nmatchQ({1, 2}, {1, 2})\nmatchQ(x, y)"],
       "Properties and relations": ["%ws\nselect({f(1), g(2), f(3)}, e |-> matchQ(e, f(?_))) = cases({f(1), g(2), f(3)}, f(?_))"]},
      related=["cases", "deleteCases", "headQ"]),

    E("headQ", [("headQ(expr, head)", "true when the head of expr is the named head (a string).")],
      ["Head test: x_Integer, x_Symbol, ..."],
      ["Mathematica: the test behind patterns `x_Integer`, `x_Symbol`, `x_List`, ... (`Head[expr] === h`). The head is "
       "a string: \"Integer\", \"Rational\" (any rational number, integers included), \"Complex\", \"Symbol\", "
       "\"List\", \"Plus\", \"Times\", \"Power\", or the name of a function `\"f\"` for `f(...)`. Use it inside "
       "`cond(?n, headQ(n, \"Integer\"))` patterns or in a predicate."],
      {"Basic examples": ["%ws\nheadQ(5, \"Integer\")\nheadQ(1/2, \"Integer\")\nheadQ(1/2, \"Rational\")"],
       "Scope": ["%ws\nheadQ(x, \"Symbol\")\nheadQ(x + y, \"Plus\")\nheadQ(x y, \"Times\")\nheadQ(x^2, \"Power\")\n"
                 "headQ(f(x), \"f\")\nheadQ({1}, \"List\")\nheadQ(2 I, \"Complex\")"],
       "Properties and relations": ["%ws\nselect({1, x, 2, f(x), y}, e |-> headQ(e, \"Symbol\"))"]},
      related=["matchQ", "cases", "select"]),

    # ------------------------------------------------------------------ transforming
    E("map", [("map(f, list)", "the list {f(e1), f(e2), ...}."),
              ("map(f, a + b + ...)", "f applied to each term of a sum or factor of a product, rebuilt with the same head.")],
      ["Map", "ParallelMap"],
      ["Mathematica: `Map[f, list]` (level 1) and `Map[f, a + b]`. `f` is a name or a pure function. For a "
       "sum or product the head is kept (`map(f, a + b)` is `f(a) + f(b)`); an atom is returned unchanged "
       "(`map(f, x)` is `x`).",
       "Only level 1 is mapped: the function receives each sublist whole, `map(total, {{1, 2}, {3}})` is `{3, 3}`."],
      {"Basic examples": ["%ws\nmap(f, {1, 2, 3})\nmap(x |-> x^2, {1, 2, 3})"],
       "Scope": ["%ws\nmap(f, a + b)\nmap(f, x)\nmap(total, {{1, 2}, {3}})\nmap(x |-> x > 2, {1, 2, 3})"],
       "Properties and relations": ["%ws\ntotal(map(k |-> 1/k, range(4)))\nmap(f, join({1}, {2})) = join(map(f, {1}), map(f, {2}))"]},
      related=["mapApply", "mapAt", "mapThread", "apply"]),

    E("mapApply", [("mapApply(f, list)", "f applied to the elements of each sublist: {f(x1, x2, ...), ...}.")],
      ["Apply at level 1 (f @@@ list)"],
      ["Mathematica: `Apply[f, list, {1}]`, or `f @@@ list`. Each element of `list` must be a list; its elements "
       "become the arguments of `f`."],
      {"Basic examples": ["%ws\nmapApply(f, {{1, 2}, {3, 4}})"],
       "Scope": ["%ws\nmapApply((a, b) |-> a b, {{1, 2}, {3, 4}})\nmapApply(f, {{1}, {2, 3}, {}})"],
       "Properties and relations": ["%ws\nmapApply(f, {{1, 2}, {3, 4}}) = map(r |-> applyList(f, r), {{1, 2}, {3, 4}})"]},
      related=["applyList", "map", "mapThread"]),

    E("mapAt", [("mapAt(f, list, k)", "list with f applied to its k-th element (negative k counts from the end)."),
                ("mapAt(f, list, {i, j, ...})", "f applied to the deep part list[[i, j, ...]]."),
                ("mapAt(f, list, {{p1}, {p2}, ...})", "f applied at several positions, each pi an index or an index list.")],
      ["MapAt"],
      ["Mathematica: `MapAt[f, list, k]`, `MapAt[f, list, {i, j}]` and `MapAt[f, list, {{i}, {j}}]`; positions are "
       "1-based. A flat list of integers is one deep position, a list of lists several positions.",
       "A position out of range is an error that names the valid range (`mapAt: position 5 out of range 1 .. 4`)."],
      {"Basic examples": ["%ws\nmapAt(f, {a, b, c, d}, 2)\nmapAt(f, {a, b, c, d}, -1)"],
       "Scope": ["%ws\nmapAt(f, {a, b, c, d}, {{1}, {3}})\nmapAt(f, {{a, b}, {c, d}}, {2, 1})\nmapAt(f, {{a, b}, {c, d}}, {{1, 2}, {2, 1}})"],
       "Properties and relations": ["%ws\nmapAt(x |-> 0, {1, 2, 3}, 2)\nmapAt(x |-> x^2, range(5), {{2}, {4}})"]},
      related=["map", "part", "delete"]),

    E("mapThread", [("mapThread(f, {l1, l2, ...})", "the list {f(l1[1], l2[1], ...), f(l1[2], l2[2], ...), ...}.")],
      ["MapThread"],
      ["Mathematica: `MapThread[f, {l1, l2, ...}]`. `f` takes one argument per list. Difference: lists of unequal "
       "length are not an error; the result stops at the shortest list (`mapThread(f, {{a, b, c}, {1, 2}})` is "
       "`{f(a, 1), f(b, 2)}`)."],
      {"Basic examples": ["%ws\nmapThread(f, {{a, b}, {c, d}})\nmapThread((x, y) |-> x + y, {{1, 2, 3}, {10, 20, 30}})"],
       "Scope": ["%ws\nmapThread((a, b, c) |-> a + b + c, {{1, 2}, {3, 4}, {5, 6}})\nmapThread(f, {{a, b, c}, {1, 2}})"],
       "Properties and relations": ["%ws\nmapThread((x, y) |-> x y, {{1, 2, 3}, {4, 5, 6}})\n{1, 2, 3} * {4, 5, 6}",
                                    "%ws\ntotal(mapThread((x, y) |-> x y, {{1, 2, 3}, {4, 5, 6}}))"]},
      related=["map", "mapApply", "outer", "thread"]),

    E("thread", [("thread(f(l1, l2, ...))", "f threaded over its list arguments: {f(l1[1], l2[1], ...), ...}; non-list arguments repeat."),
                 ("thread(lhs = rhs)", "an equation or rule of two lists as the list of elementwise equations or rules.")],
      ["Thread"],
      ["Mathematica: `Thread[f[{a, b}, {c, d}]]`. The list arguments must have the same length; an argument that is "
       "not a list is repeated: `thread(f({a, b}, c))` is `{f(a, c), f(b, c)}`. Equations and rules of lists thread "
       "too, which turns `{x, y} = {1, 2}` into the system `{x = 1, y = 2}`. Plain arithmetic on lists is already "
       "elementwise (`{1, 2} + {3, 4}` is `{4, 6}`), so `thread` is needed only for other heads.",
       "`mapThread(f, {l1, l2})` is the same with the lists collected in one list."],
      {"Basic examples": ["%ws\nthread(f({a, b}, {c, d}))\nthread(f({a, b}, c))"],
       "Scope": ["%ws\nthread({a, b} = {c, d})\nthread({x, y} -> {1, 2})"],
       "Properties and relations": ["%ws\nthread(f({a, b}, {c, d})) = mapThread(f, {{a, b}, {c, d}})"]},
      related=["mapThread", "map"]),

    E("apply", [("apply(A, f)", "the operator A (built with `op`, a sum, product or power of operators) applied to the function f.")],
      ["operator application"],
      ["Not Mathematica's `Apply` (that is `applyList`). `apply(A, f)` applies a noncommutative-algebra operator "
       "made by `op(g |-> ...)` (or a combination `A + B`, `A B`, `A^2`, `comm(A, B)`) to an expression; if A is a "
       "user function it is simply called with f."],
      {"Basic examples": ["%ws\nD := op(g |-> diff[x](g))\napply(D, x^3)"],
       "Scope": ["%ws\nD := op(g |-> diff[x](g))\nX := op(g |-> x g)\napply(D^2, x^3)\napply(comm(D, X), x^3)"],
       "Properties and relations": ["%ws\nD := op(g |-> diff[x](g))\nX := op(g |-> x g)\napply(comm(D, X), h(x)) = h(x)"]},
      related=["op", "applyList", "map"]),

    E("op", [("op(f)", "the operator g -> f(g) from a function f (a pure function or a name), usable in sums, products and powers.")],
      ["Operator"],
      ["Builds a linear operator object for the noncommutative-algebra tools, e.g. `D := op(g |-> diff[x](g))`. "
       "Operators combine with `+`, `*` (composition) and `^` (iterated composition), `comm` and `anticomm`, and are "
       "evaluated with `apply(A, expr)`. An operator passed to `op` is returned unchanged; anything else that is "
       "not a function is an error."],
      {"Basic examples": ["%ws\nD := op(g |-> diff[x](g))\napply(D, x^3)"],
       "Scope": ["%ws\nD := op(g |-> diff[x](g))\nX := op(g |-> x g)\napply(X D, x^2)\napply(D X, x^2)"],
       "Properties and relations": ["%ws\nD := op(g |-> diff[x](g))\nX := op(g |-> x g)\napply(D X - X D, sin(x)) = sin(x)"]},
      related=["apply", "map"]),

    E("applyList", [("applyList(f, list)", "f called with the elements of list as its arguments: f(e1, e2, ...).")],
      ["Apply (f @@ list)"],
      ["Mathematica: `Apply[f, list]`, or `f @@ list`, at level 0. `f` is a name (the result stays symbolic) or a "
       "function taking one argument per element (`applyList((a, b) |-> a + b, {1, 2})` is 3)."],
      {"Basic examples": ["%ws\napplyList(f, {1, 2, 3})\napplyList((a, b) |-> a + b, {1, 2})"],
       "Properties and relations": ["%ws\napplyList(f, {a, b}) = f(a, b)\ntimesList({2, 3, 4})\napplyList((a, b, c) |-> a b c, {2, 3, 4})"]},
      related=["mapApply", "apply", "timesList"]),

    E("outer", [("outer(f, l1, l2)", "the matrix {{f(a, b) for b in l2} for a in l1}."),
                ("outer(f, l1, l2, l3, ...)", "the nested list, one level per list, of f(a, b, c, ...) over all combinations.")],
      ["Outer"],
      ["Mathematica: `Outer[f, l1, l2]`. The result nests one level per list (a matrix for two lists, a cube "
       "for three), the last list varying fastest. The lists are not flattened further; each is used at its top level."],
      {"Basic examples": ["%ws\nouter(f, {1, 2}, {a, b, c})\nouter((x, y) |-> x y, {1, 2, 3}, {1, 2, 3})"],
       "Scope": ["%ws\nouter(f, {1, 2}, {3}, {4, 5})"],
       "Properties and relations": ["%ws\ndimensions(outer(f, range(3), range(4)))\nouter((i, j) |-> i + j, {1, 2}, {10, 20}) = array((i, j) |-> i + 10 j, {2, 2})"]},
      related=["tuples", "mapThread", "array"]),

    E("fold", [("fold(f, x, list)", "f applied successively: f(f(f(x, e1), e2), e3), ..."),
               ("fold(f, list)", "the same, starting from the first element of list.")],
      ["Fold"],
      ["Mathematica: `Fold[f, x, list]` and `Fold[f, list]`. `f` takes (accumulator, element). An empty list gives "
       "x in the 3-argument form; `fold(f, {})` is an error."],
      {"Basic examples": ["%ws\nfold(f, x, {1, 2})\nfold((a, b) |-> a + 2 b, 0, {1, 2, 3})"],
       "Scope": ["%ws\nfold((a, b) |-> f(a, b), {1, 2, 3})\nfold(f, x, {})"],
       "Properties and relations": ["%ws\nfold((a, b) |-> 10 a + b, 0, {1, 2, 3})\nfold((a, b) |-> a b, 1, range(5)) = timesList(range(5))"]},
      related=["nest", "nestList", "accumulate", "total"]),

    E("nest", [("nest(f, x, n)", "f applied n times to x.")],
      ["Nest"],
      ["Mathematica: `Nest[f, x, n]`. `f` is a name or a pure function of one argument; n is a non-negative "
       "integer (`nest(f, x, 0)` is x)."],
      {"Basic examples": ["%ws\nnest(f, x, 3)\nnest(x |-> 2 x, 1, 10)"],
       "Properties and relations": ["%ws\nnest(f, x, 0)\nnest(f, x, 3) = last(nestList(f, x, 3))"]},
      related=["nestList", "fold"]),

    E("nestList", [("nestList(f, x, n)", "the list {x, f(x), f(f(x)), ..., f^n(x)} of n + 1 iterates.")],
      ["NestList"],
      ["Mathematica: `NestList[f, x, n]`. The list has n + 1 elements, starting with x itself."],
      {"Basic examples": ["%ws\nnestList(f, x, 3)\nnestList(x |-> x^2, 2, 4)"],
       "Properties and relations": ["%ws\nlength(nestList(f, x, 5))\nnestList(x |-> x + 1, 0, 4) = range(0, 4)"]},
      related=["nest", "fold", "accumulate"]),

    E("accumulate", [("accumulate(list)", "the running sums {e1, e1 + e2, e1 + e2 + e3, ...}.")],
      ["Accumulate"],
      ["Mathematica: `Accumulate[list]`. Elements may be numbers, symbols or equal-length lists (summed "
       "elementwise); the empty list gives `{}`."],
      {"Basic examples": ["%ws\naccumulate({1, 2, 3, 4})\naccumulate({a, b, c})"],
       "Scope": ["%ws\naccumulate({{1, 2}, {3, 4}})\naccumulate({1/2, 1/3, 1/6})\naccumulate({})"],
       "Properties and relations": ["%ws\ndifferences(accumulate({2, 5, 7}))\nlast(accumulate(range(10))) = total(range(10))"]},
      related=["differences", "total", "fold"]),

    E("differences", [("differences(list)", "the successive differences {e2 - e1, e3 - e2, ...}.")],
      ["Differences"],
      ["Mathematica: `Differences[list]` (first order only; no order argument). Elements may be equal-length "
       "lists, differenced componentwise. A list of fewer than two elements gives `{}`."],
      {"Basic examples": ["%ws\ndifferences({1, 4, 9, 16})\ndifferences({1/2, 1/3, 1/6})"],
       "Scope": ["%ws\ndifferences({{1, 1}, {2, 3}, {4, 8}})\ndifferences({1})"],
       "Properties and relations": ["%ws\ndifferences(map(k |-> k^2, range(6)))\ndifferences(accumulate({3, 1, 4, 1, 5})) = rest({3, 1, 4, 1, 5})"]},
      related=["accumulate", "total", "partition"]),

    E("total", [("total(list)", "the sum of the elements of list (0 for the empty list).")],
      ["Total"],
      ["Mathematica: `Total[list]` (first level only). Elements may be symbols or equal-length lists, which are "
       "added elementwise (`total({{1, 2}, {3, 4}})` is `{4, 6}`)."],
      {"Basic examples": ["%ws\ntotal({1, 2, 3})\ntotal({a, b})"],
       "Scope": ["%ws\ntotal({{1, 2}, {3, 4}})\ntotal({1/2, 1/3, 1/6})\ntotal({})"],
       "Properties and relations": ["%ws\ntotal(range(100))\ntotal(array(k |-> k^2, 4))"]},
      related=["timesList", "accumulate", "fold"]),

    E("timesList", [("timesList(list)", "the product of the elements of list (1 for the empty list).")],
      ["Times @@ list"],
      ["Mathematica: `Times @@ list` (there is no `Times` list function by this name). Lists inside are "
       "multiplied elementwise (`timesList({{1, 2}, {3, 4}})` is `{3, 8}`)."],
      {"Basic examples": ["%ws\ntimesList({1, 2, 3, 4})\ntimesList({a, b})"],
       "Scope": ["%ws\ntimesList({{1, 2}, {3, 4}})\ntimesList({})"],
       "Properties and relations": ["%ws\ntimesList(range(5))\ntimesList({2, 3, 4}) = applyList((a, b, c) |-> a b c, {2, 3, 4})"]},
      related=["total", "applyList", "fold"]),

    E("flatten", [("flatten(list)", "list with all nested lists spliced into one flat list."),
                  ("flatten(list, n)", "list flattened to at most n levels.")],
      ["Flatten"],
      ["Mathematica: `Flatten[list]` and `Flatten[list, n]`. `flatten(list, 1)` removes one level of nesting; "
       "`flatten(list, 0)` leaves it alone. A non-list argument is returned in a one-element list "
       "(`flatten(5)` is `{5}`). Only lists are flattened, not other heads."],
      {"Basic examples": ["%ws\nflatten({1, {2, {3, {4}}}})\nflatten({1, {2, {3, {4}}}}, 1)"],
       "Scope": ["%ws\nflatten({1, {2, {3, {4}}}}, 2)\nflatten({})\nflatten(5)"],
       "Properties and relations": ["%ws\nlength(flatten({{1, 2}, {3, {4}}}))\nflatten({{1, 2}, {3, 4}}) = join({1, 2}, {3, 4})"]},
      related=["join", "partition", "dimensions"]),

    E("partition", [("partition(list, n)", "the consecutive non-overlapping sublists of length n (an incomplete tail is dropped)."),
                    ("partition(list, n, d)", "the sublists of length n starting every d elements.")],
      ["Partition"],
      ["Mathematica: `Partition[list, n]` and `Partition[list, n, d]`. A tail shorter than n is dropped "
       "(`partition({1, 2}, 3)` is `{}`). `d = 1` gives all the overlapping windows."],
      {"Basic examples": ["%ws\npartition({1, 2, 3, 4, 5, 6, 7}, 3)\npartition({1, 2, 3, 4, 5}, 2, 1)"],
       "Scope": ["%ws\npartition({1, 2, 3, 4, 5, 6}, 4, 2)\npartition({1, 2}, 3)"],
       "Properties and relations": ["%ws\nL := {1, 4, 9, 16}\nmap(w |-> (last(w) - first(w)), partition(L, 2, 1))\ndifferences(L)",
                                    "%ws\nflatten(partition(range(6), 2)) = range(6)"]},
      related=["flatten", "differences", "take"]),

    E("reverse", [("reverse(list)", "list in reverse order.")],
      ["Reverse"],
      ["Mathematica: `Reverse[list]`, top level. A sum or product gives the list of its terms in reverse "
       "canonical order (`reverse(a + b)` is `{b, a}`)."],
      {"Basic examples": ["%ws\nreverse({1, 2, 3})"],
       "Scope": ["%ws\nreverse(a + b)\nreverse({})"],
       "Properties and relations": ["%ws\nreverse(reverse({1, 2, 3}))\nfirst(reverse({a, b, c})) = last({a, b, c})"]},
      related=["sort", "first", "last"]),

    E("sort", [("sort(list)", "list in canonical order: numbers by value, then everything else by printed form."),
               ("sort(list, order)", "list sorted so that order(a, b) is true when a comes before b.")],
      ["Sort"],
      ["Mathematica: `Sort[list]` and `Sort[list, p]`. The default order puts numbers (including `pi` and "
       "fractions) first by their numerical value, then the rest by their printed text; lists compare "
       "by their text, so `{{2, 1}, {1, 5}, {1, 2}}` sorts to `{{1, 2}, {1, 5}, {2, 1}}`. This differs in detail "
       "from Mathematica's canonical order for mixed symbolic data.",
       "The ordering function is a two-argument predicate returning true or false; a comparison is a valid "
       "body, `(a, b) |-> a > b`. The sort is stable."],
      {"Basic examples": ["%ws\nsort({3, 1, 2})\nsort({b, a, c})"],
       "Scope": ["%ws\nsort({pi, 3, 1/2, 2})\nsort({x, 2, y, 1})\nsort({{2, 1}, {1, 5}, {1, 2}})",
                 "%ws\nsort({3, 1, 2}, (a, b) |-> a > b)\nsort({3, 1, 2}, (a, b) |-> a < b)"],
       "Properties and relations": ["%ws\nreverse(sort({3, 1, 2})) = sort({3, 1, 2}, (a, b) |-> a > b)\nfirst(sort({5, 2, 8}))"]},
      related=["reverse", "union", "deleteDuplicates"]),

    E("deleteDuplicates", [("deleteDuplicates(list)", "list with repeated elements removed, keeping the first occurrence of each.")],
      ["DeleteDuplicates"],
      ["Mathematica: `DeleteDuplicates[list]`. Elements are compared by equality (`1/2` and `2/4` are the same), "
       "the original order is kept (unlike `union`, which sorts)."],
      {"Basic examples": ["%ws\ndeleteDuplicates({3, 1, 3, 2, 1})"],
       "Scope": ["%ws\ndeleteDuplicates({{1, 2}, {1, 2}, {2}})\ndeleteDuplicates({1/2, 2/4, 1/3})\ndeleteDuplicates({})"],
       "Properties and relations": ["%ws\nsort(deleteDuplicates({3, 1, 3, 2, 1})) = union({3, 1, 3, 2, 1})"]},
      related=["union", "sort", "count"]),

    E("union", [("union(l1, l2, ...)", "the sorted list of the distinct elements occurring in any of the lists.")],
      ["Union"],
      ["Mathematica: `Union[l1, l2, ...]`. The result is sorted with the order of `sort` and has no repeated "
       "elements; with one list it sorts and deduplicates."],
      {"Basic examples": ["%ws\nunion({3, 1, 2}, {2, 5})\nunion({b, a, b})"],
       "Properties and relations": ["%ws\nunion({1, 2}, {2, 3}) = sort(deleteDuplicates(join({1, 2}, {2, 3})))\nunion({})"]},
      related=["intersection", "complement", "deleteDuplicates", "sort"]),

    E("complement", [("complement(all, l1, l2, ...)", "the sorted distinct elements of `all` that occur in none of the other lists.")],
      ["Complement"],
      ["Mathematica: `Complement[all, l1, l2, ...]`. The result is sorted and without repetitions."],
      {"Basic examples": ["%ws\ncomplement({1, 2, 3, 4, 5}, {2, 4})\ncomplement({1, 2, 3, 4, 5}, {2}, {5})"],
       "Scope": ["%ws\ncomplement({3, 2, 1, 1}, {9})\ncomplement({a, b}, {a, b})"],
       "Properties and relations": ["%ws\nunion(complement({1, 2, 3}, {2}), {2}) = union({1, 2, 3})"]},
      related=["union", "intersection", "deleteCases"]),

    E("intersection", [("intersection(l1, l2, ...)", "the sorted distinct elements common to all the lists.")],
      ["Intersection"],
      ["Mathematica: `Intersection[l1, l2, ...]`. The result is sorted and without repetitions."],
      {"Basic examples": ["%ws\nintersection({1, 2, 3, 4}, {3, 4, 5}, {4, 3})\nintersection({1, 2, 3}, {4})"],
       "Properties and relations": ["%ws\nintersection({1, 2, 3}, {2, 3, 4}) = complement({1, 2, 3}, complement({1, 2, 3}, {2, 3, 4}))"]},
      related=["union", "complement", "memberQ"]),

    E("sow", [("sow(x)", "records x in the innermost enclosing `reap` and returns x.")],
      ["Sow"],
      ["Mathematica: `Sow[x]` with `Reap[expr]`. `reap(expr)` returns `{value, {{x1, x2, ...}}}` where the inner list holds "
       "the values sown while the expression was evaluated, or `{value, {}}` if nothing was sown. Tags "
       "(`Sow[x, tag]`) are not supported, so there is a single list of sown values. Outside `reap`, `sow(x)` just returns x."],
      {"Basic examples": ["%ws\nreap(sow(a))\nreap(map(sow, {1, 2, 3}))"],
       "Scope": ["%ws\nreap(1 + 1)\nreap(map(x |-> sow(x^2), range(4)))"],
       "Properties and relations": ["%ws\nsow(5)\nlast(reap(map(sow, {a, b})))"]},
      related=["map", "select"]),

    # ------------------------------------------------------------------ combinatorics
    E("subsets", [("subsets(list)", "all sublists (in position order), from the empty one to the whole list."),
                  ("subsets(list, n)", "all sublists of at most n elements."),
                  ("subsets(list, {n})", "all sublists of exactly n elements."),
                  ("subsets(list, {m, n})", "all sublists with m to n elements.")],
      ["Subsets"],
      ["Mathematica: `Subsets[list]`, `Subsets[list, n]`, `Subsets[list, {n}]`, `Subsets[list, {m, n}]`. Order: by size, "
       "then lexicographic by position. Subsets are of positions, so repeated elements give repeated "
       "subsets. `n` larger than the list is allowed. A list of k elements has 2^k subsets."],
      {"Basic examples": ["%ws\nsubsets({a, b, c})\nsubsets({a, b, c}, 2)"],
       "Scope": ["%ws\nsubsets({a, b, c, d}, {2})\nsubsets({a, b, c, d}, {2, 3})\nsubsets({})\nsubsets({a, b}, 5)"],
       "Properties and relations": ["%ws\nlength(subsets(range(5)))\nlength(subsets(range(6), {3}))"]},
      related=["permutations", "tuples", "integerPartitions"]),

    E("permutations", [("permutations(list)", "all distinct orderings of list, in lexicographic order of positions."),
                       ("permutations(list, n)", "all distinct arrangements of n elements."),
                       ("permutations(list, {n})", "the same.")],
      ["Permutations"],
      ["Mathematica: `Permutations[list]` and `Permutations[list, n]` / `{n}`. Orderings that coincide as "
       "lists are listed once (`permutations({1, 1, 2})` has 3 elements). `permutations({})` is `{{}}`. "
       "Unlike Mathematica, `permutations(list, n)` gives exactly n elements, not up to n."],
      {"Basic examples": ["%ws\npermutations({a, b, c})\npermutations({a, b, c}, 2)"],
       "Scope": ["%ws\npermutations({1, 1, 2})\npermutations({a, a}, 1)\npermutations({})"],
       "Properties and relations": ["%ws\nlength(permutations(range(5)))\nlength(permutations(range(5), 2))"]},
      related=["subsets", "tuples", "integerPartitions"]),

    E("integerPartitions", [("integerPartitions(n)", "all partitions of n into positive parts, each in decreasing order."),
                            ("integerPartitions(n, k)", "the partitions with at most k parts."),
                            ("integerPartitions(n, {k})", "the partitions with exactly k parts."),
                            ("integerPartitions(n, {j, k})", "the partitions with j to k parts.")],
      ["IntegerPartitions"],
      ["Mathematica: `IntegerPartitions[n]`, `[n, k]`, `[n, {k}]`, `[n, {j, k}]`. The partitions are in Mathematica's order "
       "(largest first part first, i.e. reverse lexicographic). `integerPartitions(0)` is `{{}}`, the one empty partition. The part-size restrictions of Mathematica (third argument) are not supported."],
      {"Basic examples": ["%ws\nintegerPartitions(5)\nintegerPartitions(5, 2)"],
       "Scope": ["%ws\nintegerPartitions(6, {3})\nintegerPartitions(4, {1, 2})\nintegerPartitions(3, 5)"],
       "Properties and relations": ["%ws\nmap(total, integerPartitions(5))\nlength(integerPartitions(10))"]},
      related=["subsets", "permutations", "tuples"]),

    # ------------------------------------------------------------------ parts and heads
    E("part", [("part(expr, i)", "the i-th part of a list or expression (1-based; negative i counts from the end)."),
               ("part(expr, i, j, ...)", "the part at successive levels, as `expr[[i, j, ...]]`."),
               ("part(expr, {i1, i2, ...})", "the list of the parts at those indices."),
               ("part(expr, All, j)", "the j-th part of every element."),
               ("part(expr, span(i, j))", "the parts i through j (a span; `span(2, -1)` is from the second to the last)."),
               ("part(expr, i .. j)", "the same for a positive range.")],
      ["Part", "expr[[i]]"],
      ["Mathematica: `Part[expr, i, j, ...]` (`expr[[i, j]]`). Indices start at 1, negative ones count from the "
       "end, a list of indices selects several parts, `All` takes every element at that level. A sum or product "
       "is addressed by its terms or factors in canonical order (`part(1 + x + x^2, 2)` is `x`); the head `f(a, b)` "
       "has parts a and b; `a -> b` has parts a and b.",
       "Mathematica's `i ;; j` cannot be written in scripts, because `;` separates statements: use `span(i, j)` "
       "(negative ends allowed) or, for positive ends, `i .. j`. An index out of range, or 0, is an error that names "
       "the valid range (`part: index 5 out of range 1 .. 2`)."],
      {"Basic examples": ["%ws\npart({a, b, c, d}, 2)\npart({a, b, c, d}, -1)\npart({{1, 2}, {3, 4}}, 2, 1)"],
       "Scope": ["%ws\npart({a, b, c, d}, {1, 3})\npart({{1, 2}, {3, 4}}, All, 2)\npart(1 + x + x^2, 2)\npart(f(a, b), 1)\npart({a, b, c, d}, span(2, -1))\npart({a, b, c, d}, 2 .. 3)"],
       "Properties and relations": ["%ws\npart({a, b, c}, 1) = first({a, b, c})\npart({a, b, c}, -1) = last({a, b, c})\n"
                                    "part({{1, 2}, {3, 4}}, All, 1) = map(first, {{1, 2}, {3, 4}})"]},
      related=["first", "last", "take", "mapAt"]),

    E("span", [("span(i, j)", "the parts i through j, for use as an index in `part`.")],
      ["Span", ";;"],
      ["Mathematica: `i ;; j` (`Span`). Negative ends count from the end: `span(2, -1)` is from the second part to the "
       "last. `;;` itself cannot be written in a script, because `;` separates statements; use `span`, or `i .. j` "
       "when both ends are positive. `span` is only meaningful as an argument of `part`; alone it stays an "
       "unevaluated `Span(i, j)`."],
      {"Basic examples": ["%ws\npart({a, b, c, d, e}, span(2, 4))\npart({a, b, c, d, e}, span(2, -1))"],
       "Scope": ["%ws\npart({{1, 2, 3}, {4, 5, 6}}, All, span(2, 3))\nspan(2, 3)"],
       "Properties and relations": ["%ws\npart({a, b, c, d, e}, 2 .. 4) = part({a, b, c, d, e}, span(2, 4))\npart({a, b, c}, span(1, -1)) = {a, b, c}"]},
      related=["part", "take", "drop"]),

    E("listQ", [("listQ(e)", "true when e is a list.")],
      ["ListQ"],
      ["Mathematica: `ListQ[e]`. True for `{...}` and the empty list, false for a number, a symbol, a call of any "
       "other head, and a sum or product (which other list functions read as lists of terms but which are not lists)."],
      {"Basic examples": ["%ws\nlistQ({1, 2})\nlistQ({})\nlistQ(5)"],
       "Scope": ["%ws\nlistQ(f(x))\nlistQ(a + b)\nlistQ({{1}, {2}})"],
       "Properties and relations": ["%ws\nselect({1, {2}, 3, {4, 5}}, listQ)"]},
      related=["integerQ", "numberQ", "headQ", "length"]),

    E("first", [("first(list)", "the first element of list (or the first term or factor of a sum or product).")],
      ["First"],
      ["Mathematica: `First[list]`. An empty list is the error `first: the list is empty`. "
       "A sum or product gives its first term or factor in canonical order (`first(a + b)` is `a`); an atom is an "
       "error."],
      {"Basic examples": ["%ws\nfirst({7, 8, 9})\nfirst({{1, 2}, {3}})"],
       "Scope": ["%ws\nfirst(a + b)\nfirst(f(x, y))"],
       "Properties and relations": ["%ws\nfirst({7, 8, 9}) = part({7, 8, 9}, 1)\nfirst(rest({7, 8, 9}))"]},
      related=["last", "rest", "part"]),

    E("last", [("last(list)", "the last element of list (or the last term or factor of a sum or product).")],
      ["Last"],
      ["Mathematica: `Last[list]`. As for `first`, an empty list is the error `last: the list is empty` and a sum or product is read in "
       "canonical order (`last(a b)` is `b`)."],
      {"Basic examples": ["%ws\nlast({7, 8, 9})"],
       "Scope": ["%ws\nlast(a b)\nlast({{1, 2}, {3}})"],
       "Properties and relations": ["%ws\nlast({7, 8, 9}) = part({7, 8, 9}, -1)\nlast(most({7, 8, 9}))"]},
      related=["first", "most", "part"]),

    E("rest", [("rest(list)", "list without its first element.")],
      ["Rest"],
      ["Mathematica: `Rest[list]`. The rest of the empty list is `{}` (an error in Mathematica). A sum or product is "
       "read as a list of terms: `rest(a + b + c)` is the list `{b, c}`, not `b + c`."],
      {"Basic examples": ["%ws\nrest({1, 2, 3})\nrest({1})"],
       "Scope": ["%ws\nrest({})\nrest(a + b + c)"],
       "Properties and relations": ["%ws\nrest({1, 2, 3}) = drop({1, 2, 3}, 1)\nprepend(rest({1, 2, 3}), 1)"]},
      related=["most", "first", "drop"]),

    E("most", [("most(list)", "list without its last element.")],
      ["Most"],
      ["Mathematica: `Most[list]`. The result for the empty list is `{}`; sums and products are read as lists "
       "of terms or factors."],
      {"Basic examples": ["%ws\nmost({1, 2, 3})\nmost({1})"],
       "Scope": ["%ws\nmost({})\nmost(a + b + c)"],
       "Properties and relations": ["%ws\nmost({1, 2, 3}) = drop({1, 2, 3}, -1)\nappend(most({1, 2, 3}), 3)"]},
      related=["rest", "last", "drop"]),

    E("take", [("take(list, n)", "the first n elements of list."),
               ("take(list, -n)", "the last n elements of list.")],
      ["Take"],
      ["Mathematica: `Take[list, n]` and `Take[list, -n]`. Ranges `{m, n}` are not supported. Difference: asking for "
       "more elements than the list has returns the whole list instead of an error."],
      {"Basic examples": ["%ws\ntake({1, 2, 3, 4, 5}, 2)\ntake({1, 2, 3, 4, 5}, -2)"],
       "Scope": ["%ws\ntake({1, 2}, 5)\ntake({1, 2, 3}, 0)"],
       "Properties and relations": ["%ws\njoin(take({1, 2, 3, 4, 5}, 2), drop({1, 2, 3, 4, 5}, 2))"]},
      related=["drop", "first", "padRight"]),

    E("drop", [("drop(list, n)", "list without its first n elements."),
               ("drop(list, -n)", "list without its last n elements.")],
      ["Drop"],
      ["Mathematica: `Drop[list, n]` and `Drop[list, -n]`. Ranges `{m, n}` are not supported. Dropping more elements "
       "than there are gives `{}`."],
      {"Basic examples": ["%ws\ndrop({1, 2, 3, 4, 5}, 2)\ndrop({1, 2, 3, 4, 5}, -2)"],
       "Scope": ["%ws\ndrop({1, 2}, 5)\ndrop({1, 2, 3}, 0)"],
       "Properties and relations": ["%ws\ndrop({1, 2, 3}, 1) = rest({1, 2, 3})\ndrop({1, 2, 3}, -1) = most({1, 2, 3})"]},
      related=["take", "rest", "most", "delete"]),

    E("length", [("length(expr)", "the number of elements of a list, or of arguments of an expression (0 for an atom).")],
      ["Length"],
      ["Mathematica: `Length[expr]`. For a sum, product or function call it is the number of terms, factors or "
       "arguments (`length(a + b + c)` is 3, `length(f(x, y))` is 2); for a symbol or number 0. Only the top "
       "level is counted: `length({{1, 2}, {3}})` is 2."],
      {"Basic examples": ["%ws\nlength({1, 2, 3})\nlength({})"],
       "Scope": ["%ws\nlength(a + b + c)\nlength(f(x, y))\nlength(5)\nlength({{1, 2}, {3}})"],
       "Properties and relations": ["%ws\nlength(range(7))\nlength(flatten({{1, 2}, {3, {4}}}))"]},
      related=["dimensions", "count", "total"]),

    E("dimensions", [("dimensions(list)", "the list {n1, n2, ...} of the sizes of a nested list along each level.")],
      ["Dimensions"],
      ["Mathematica: `Dimensions[list]`. The dimensions follow the first elements while the sublists at a level have "
       "equal length; for a ragged list it stops at the ragged level (`dimensions({{1, 2}, {3}})` is `{2}`). "
       "An atom has dimensions `{}`, the empty list `{0}`."],
      {"Basic examples": ["%ws\ndimensions({{1, 2, 3}, {4, 5, 6}})\ndimensions({1, 2, 3})"],
       "Scope": ["%ws\ndimensions({{{1, 2}, {3, 4}}, {{5, 6}, {7, 8}}})\ndimensions({{1, 2}, {3}})\ndimensions({})\ndimensions(5)"],
       "Properties and relations": ["%ws\ndimensions(identity(3))\ndimensions(array((i, j) |-> i j, {2, 4}))"]},
      related=["length", "array", "constantArray", "identity"]),

    E("lhs", [("lhs(eq)", "the left-hand side of an equation or rule; any other expression is returned unchanged.")],
      ["Lhs"],
      ["Mathematica: `lhs[eq]` (the `Equal`/`Rule` first argument). Works on equations `a = b` and on rules `x -> v`. "
       "Anything else is returned as is (`lhs(5)` is 5)."],
      {"Basic examples": ["%ws\nlhs(x + 1 = 2)\nlhs(x -> 3)"],
       "Scope": ["%ws\ne := (u = v + 1)\nlhs(e)\nlhs(5)"],
       "Properties and relations": ["%ws\ne := (u = v + 1)\nlhs(e) - rhs(e)\nmap(lhs, {a -> 1, b -> 2})"]},
      related=["rhs", "part"]),

    E("rhs", [("rhs(eq)", "the right-hand side of an equation or rule; any other expression is returned unchanged.")],
      ["Rhs"],
      ["Mathematica: `rhs[eq]` (the second argument of `Equal` or `Rule`). Works on equations `a = b` and on rules "
       "`x -> v`; anything else is returned as is (`rhs({1})` is `{1}`)."],
      {"Basic examples": ["%ws\nrhs(x + 1 = 2)\nrhs(x -> 3)"],
       "Scope": ["%ws\nrhs({1})\nmap(rhs, {a -> 1, b -> 2})"],
       "Properties and relations": ["%ws\ne := (u = v + 1)\nrhs(e)\nlhs(e) = rhs(e)"]},
      related=["lhs", "part"]),
]
