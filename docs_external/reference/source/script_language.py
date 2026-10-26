"""Reference sources: the .ws language: special forms, scoping, objects and operators."""

from build_reference import entry

G = ["script-language"]


def _setup(files=None):
    """Interpreter for an entry's %ws examples; with files, a private directory the script runs in."""
    return ("import io, os, tempfile\nimport wolfsymb.script as _s\n"
            "_tmp = tempfile.TemporaryDirectory()\n"
            f"for _n, _t in {(files or {})!r}.items():\n"
            "    open(os.path.join(_tmp.name, _n), 'w').write(_t)\n"
            "class _I(_s.Interpreter):\n"
            "    def run(self, text, name='<script>'):\n"
            "        old = os.getcwd(); os.chdir(_tmp.name)\n"
            "        try:\n            return super().run(text, name)\n"
            "        finally:\n            os.chdir(old)\n"
            "__ws__ = _I(io.StringIO(), echo=True)\n__ws__.echo_source = False\n_s._CURRENT = __ws__\n")


S = _setup()
FILES = {
    "mech.ws": "m := 2\nT(v) := m v^2 / 2\nhelper := 5\n",
    "mechx.ws": "m := 2\nT(v) := m v^2 / 2\nhelper := 5\nexport(T, m)\n",
    "consts.ws": "a := 1\nb := a + 1\n",
}
SF = _setup(FILES)

PAIR = 'Pair := class("Two numbers.", fields(a, b := 1), ratio := a / b, scaled(k) := k ratio)\n'

SQ = 'Sq := class("Squares.", fields(a, b), sa := a^2, sb := b^2)\n'

GUIDE = dict(
    name="script-language",
    title="Scripts: the language",
    summary="""
The forms of the .ws script language, one page each. A form is an ordinary call in the FacetIR Surface
syntax whose arguments are not all evaluated first: binders (`table[k : 1 .. 4](k^2)`), definitions
(`f(x) := ...`), scopes (`block`, `dynamicBlock`, `module`) or output (`print`). Indices written `v[i]` start at 0;
the list functions called as `part(...)`, `setPart(...)` count from 1, as Mathematica does.
Names are immutable values: assigning `x := 3` never changes an expression that already contains the symbol x.
Binder variables (`k` in `table[k : ...]`, `x` in `lim[x -> a]`) are always local symbols, even when the name has a value.
""",
    sections=[
        ("Definitions and operators", ["operators", "assume", "assuming", "setCase", "setPart", "clear", "deps", "lam", "subst"]),
        ("Control flow", ["if", "cond", "do", "while", "void"]),
        ("Sums, products, tables and limits", ["table", "sum", "product", "lim", "reap", "fderiv"]),
        ("Scoping and modules", ["block", "local", "dynamicBlock", "with", "module", "import", "export", "load"]),
        ("Objects", ["cached", "fields", "members", "save", "get", "at"]),
        ("Output", ["print", "show"]),
        ("Algebras and indices", ["lieAlgebra", "indices", "indexRange"]),
    ],
)

ENTRIES = [
    entry("operators",
          [("name := expr", "binds a value (immutable; a rebinding replaces the name)."),
           ("f(x, y) := body", "defines a function; `f(0) := 1` adds a clause for literal arguments, `f(?u) := ...` a pattern clause."),
           ("a, b := list", "destructuring: binds a and b to the elements of a list."),
           ("lhs = rhs", "an equation (a value that can be solved for or checked); in a condition it is decided by simplification."),
           ("x -> v, list(x -> 1, y -> 2)", "rules; a bare name on the left is the symbol."),
           ("e /. rules", "replaces everything matching the rules (Mathematica `ReplaceAll`)."),
           ("!c", "not c: `!a && b` is `not(a) && b`, `!a = b` is `not(a = b)`."),
           ("e // f, e // f(a)", "postfix application: `f(e)`, `f(e, a)`."),
           ("a && b, a || b", "logic, short-circuit when decided; `eq1 && eq2` collects equations into a system."),
           ("a < b, a > b, a <= b, a >= b, a != b", "comparisons: true or false when decided, else an unevaluated predicate."),
           ("obj::m, obj::f(x)", "a member of an object or module (see class, module)."),
           ("e @ subst(x -> v), f(x) := body @ uses(g)", "options: attributes after `@`, the loosest operator."),
           ("?x, ?x...", "pattern variables in definitions and rules: one argument, and a sequence.")],
          module="wolfsymb.script",
          aliases=["/.", "//", "->", ":=", "::", "&&", "||", "<", ">", "<=", ">=", "!=", "=", "!"],
          details=["Mathematica: `:=` is `=` (values here are computed once, on assignment), `=` is `==`, `/.` is `ReplaceAll`, "
                   "`->` is `Rule`, `//` is the postfix `//`, `?x` is `x_`, `?x...` is `x___`.",
                   "Precedence: `/.` binds tighter than `=`, `:=` and `|->`, so `a := e /. x -> 1` assigns the substituted "
                   "value and `check(e /. x -> 1 = 0)` compares after substituting. `//` is the loosest apart from `@`: "
                   "`a := e // f` assigns `f(e)`. `::` binds like a call.",
                   "Prefix `!` is `not`: it binds tighter than `&&` and looser than `=`, so `!a && b` is `not(a) && b` and "
                   "`!a = b` is `not(a = b)`. Equations written with `=` are values: `x^2 = 4` stays an "
                   "equation, `solve(x^2 = 4, x)` solves it.",
                   "A bare name as the left side of a rule, or as a `diff`/`solve`/`coefficient` variable, is the symbol "
                   "even when it has a value (a warning is printed). A rule list can be written `{x -> 1, y -> 2}`.",
                   "Definitions: literal clauses are tried first and results are memoised; `f(x)` and `f(x, y)` coexist; "
                   "a call that no clause matches stays unevaluated. Repeated pattern variables `g(?i, ?i)` require equal "
                   "arguments, and `h(?x...)` collects a sequence.",
                   "Comparisons of symbolic quantities stay as predicates (`x < y`); inside `if`, `while` and `&&` a "
                   "predicate that cannot be decided is an error or a `piecewise` (see `if`)."],
          examples={"Basic examples": [
              "%ws\ne := a x^2 + b\ne /. x -> 2\ne /. {a -> 1, b -> 2}\n(x + 1)^2 // expand\nt := (x + 1)^2 // expand\nt",
              "%ws\nsq(x) := x^2\nsq(5)\ng(0) := 1\ng(n) := n g(n - 1)\ng(4)\na, b := {1, 2}\na + b"],
              "Equations and rules": [
                  "%ws\nx^2 = 4\nsolve(x^2 = 4, x)\nsolve(x - 4 = 0 && y - x = 1, {x, y})\nr := x -> 2\nr"],
              "Logic and comparison": [
                  "%ws\n1 < 2 && 2 < 3\n1 < 2 || foo\nnot(1 < 2)\n!(1 < 2)\n!(2 = 3) && 1 < 2\n2 >= 3\n2 != 3\nx < y"],
              "Patterns": [
                  "%ws\nf(?u) := u^2\nf(3)\nh(?x...) := total(list(x))\nh(1, 2, 3)"],
              "Options": [
                  "%ws\n(x^2 + y) @ subst(x -> 3, y -> 1)\nx^2 + y @ subst(x -> 3)\nm := 3\nT(v) := m v^2 / 2 @ uses(m)\nm := 100\nT(2)"]},
          related=["subst", "lam", "cond", "solve", "class", "module", "replace", "simplify"], guides=G, setup=S),

    entry("assume", [("assume(r > 0, M > 0)", "adds persistent facts to this interpreter.")],
          module="wolfsymb.script",
          details=["Each argument is a condition: `x > 0` (positive), `x >= 0` (nonnegative), `x < 0` (negative), `x <= 0` (nonpositive), the "
                   "mirrored forms, rational intervals, exclusions, or `element(x, reals | integers | complexes)`. Several conditions are separated by commas "
                   "or `&&`. Afterwards `simplify`, `sqrt` identities and `integrate` use the assumption: "
                   "`simplify(sqrt(r^2))` is `r`, and `simplify(sqrt(x^2))` is `-x` after `assume(x < 0)`.",
                   "Mathematica: `$Assumptions = r > 0`; the scoped version is `assuming`. The attribute `@ assume(...)` works on any expression "
                   "and follows a function's parameter: after `R(r) := simplify(sqrt(r^2)) @ assume(r > 0)`, `R(q)` is `q` for any argument q.",
                   "Composite constraints are retained as residual conditions; only conservative algebraic/interval consequences are inferred. Supported contradictions raise E_ASSUMPTION."],
          examples={"Basic examples": ["%ws\nsimplify(sqrt(r^2))\nassume(r > 0)\nsimplify(sqrt(r^2))\nsimplify(sqrt(s^2))"],
                    "Several names": ["%ws\nassume(M > 0, b > 0)\nsimplify(sqrt(M^2 b^2))"],
                    "Other conditions": ["%ws\nassume(x < 0 && element(n, integers))\nsimplify(sqrt(x^2))"],
                    "As an attribute": ["%ws\nR(r) := simplify(sqrt(r^2)) @ assume(r > 0)\nR(q)\nsimplify(sqrt(q^2))"]},
          related=["assuming", "simplify"], guides=G, setup=S),

    entry("assuming", [("assuming(conditions, body)", "script form: evaluate and refine the body under scoped facts."),
                       ("with assuming(*conditions): ...", "Python context manager: scoped facts for refinement, simplification, solve and integrate.")],
          module="wolfsymb.assumptions", aliases=["Assuming"],
          details=["Facts are active before the body evaluates. Nested scopes intersect; contradictions raise E_ASSUMPTION and exceptions restore the outer scope.",
                   "Native symbol flags and immutable fact fingerprints separate cache entries. Scopes do not declare global symbols or leak into another interpreter/thread.",
                   "Unknown conditions remain residual constraints; they are not silently ignored or treated as a general satisfiability proof."],
          examples={"Basic examples": ["%ws\nassuming(x > 0, simplify(sqrt(x^2)))\nsimplify(sqrt(x^2))",
                                       "from wolfsymb import assuming, refine, sqrt, symbol\nx = symbol('x')\nwith assuming('x<0'):\n    result = refine(sqrt(x*x))\nresult"],
                    "Several names": ["%ws\nassuming(a > 0 && b > 0, simplify(sqrt(a^2 b^2)))"]},
          related=["assume", "simplify"], guides=G, setup=S),

    entry("setCase", [("setCase(f(a, b), value)", "defines f at the evaluated arguments (a, b) to be value.")],
          module="wolfsymb.script",
          details=["Mathematica: `f[a] = value` with non-pattern arguments. The arguments are evaluated, unlike `f(0) := v` "
                   "where they are literal. The value is evaluated once; it returns the value.",
                   "The new clause takes precedence and the function's memo is cleared."],
          examples={"Basic examples": ["%ws\nfib(0) := 0\nfib(1) := 1\nfib(n) := fib(n - 1) + fib(n - 2)\nfib(10)\nsetCase(fib(10), 0)\nfib(10)\nfib(11)"],
                    "Computed arguments": ["%ws\nk := 3\nf(n) := n^2\nsetCase(f(k + 1), 99)\nf(4)\nf(5)"]},
          related=["operators", "setPart"], guides=G, setup=S),

    entry("setPart", [("setPart(m, i, v)", "m with part i replaced by v, assigned back to m."),
                      ("setPart(m, i, j, v)", "the same for part (i, j) of a matrix.")],
          module="wolfsymb.script",
          details=["Mathematica: `m[[i, j]] = v`. The first argument must be a name; the result is stored in that name "
                   "(it is a statement: it prints nothing). Indices are 1-based, negative ones count from the end, "
                   "`All` selects every part and a list selects several.",
                   "Note that `v[i]` indexing in scripts starts at 0, unlike `setPart`."],
          examples={"Basic examples": ["%ws\nv := {10, 20, 30}\nsetPart(v, 2, 99)\nv\nsetPart(v, -1, 0)\nv"],
                    "Matrices": ["%ws\nm := {{1, 2}, {3, 4}}\nsetPart(m, 1, 2, 0)\nm\nsetPart(m, 2, {7, 8})\nm"]},
          related=["at", "setCase"], guides=G, setup=S),

    entry("clear", [("clear(x, f, ...)", "the names lose their values and definitions and are plain symbols again.")],
          module="wolfsymb.script", aliases=["Clear", "ClearAll"],
          details=["Local names (see `block`) stay local: they become symbols in their scope. Arguments that are not names "
                   "(Mathematica patterns such as \"Global`*\") are ignored."],
          examples={"Basic examples": ["%ws\nx := 1\nx + 1\nclear(x)\nx + 1"],
                    "Functions": ["%ws\nf(y) := y^2\nf(3)\nclear(f)\nf(3)"]},
          related=["block", "operators"], guides=G, setup=S),

    entry("deps", [("deps(f)", "the names f imports and the names captured with them, as list(list(imports), captured)."),
                   ("deps(obj::m)", "the fields the member m reads.")],
          module="wolfsymb.script",
          details=["An isolated definition (`f(x) := body @ uses(m)` or `@ isolated`) sees only its parameters, the imported "
                   "names, built-ins and itself; imports are snapshots taken at definition. `deps` lists the imports and the "
                   "dependencies that came along with imported functions.",
                   "A function without imports gives `{{}, {}}`."],
          examples={"Functions": ["%ws\nm := 3\nT(v) := m v^2 / 2 @ uses(m)\nT(2)\nm := 100\nT(2)\ndeps(T)",
                                  "%ws\nF(x) := x^2 + c @ isolated\nc := 5\nF(2)\ndeps(F)"],
                    "Members": ["%ws\n" + PAIR + "p := Pair(a := 3, b := 4)\ndeps(p::ratio)"]},
          related=["class", "operators", "import"], guides=G, setup=S),

    entry("lam", [("x |-> body", "an anonymous function of one variable."), ("(x, y) |-> body", "an anonymous function of several variables.")],
          module="wolfsymb.script", aliases=["Function"],
          details=["Mathematica: `Function[x, body]`. The internal head `lam` is what `|->` produces; write the arrow.",
                   "The body extends over comparisons and logic: `x |-> x > 2` is a predicate (`select(l, x |-> x > 2)`) and "
                   "`map(t |-> t^2, l)` works. Only `//`, `|>` and `@` end a lambda body.",
                   "A pattern as the parameter makes a delayed pattern rule: `f(?x) |-> x^2` rewrites each `f(a)` to `a^2` "
                   "(`cases({f(1), g(2), f(3)}, f(?x) |-> x^2)` is `{1, 9}`). Inside `/.` write the rule in parentheses, "
                   "`e /. (f(?x) |-> x^2)`, because `/.` binds tighter than the left side of the arrow.",
                   "Free names in the body are read when the lambda is called (late binding, as for ordinary definitions): "
                   "a global changed afterwards changes the result.",
                   "`e @ subst(...)` inside a lambda body applies to the body: `s |-> e @ subst(u -> s)`."],
          examples={"Basic examples": ["%ws\nf := t |-> t^2 + 1\nf(3)\nh := (x, y) |-> x - y\nh(5, 2)"],
                    "Predicates": ["%ws\nselect({1, 2, 3, 4}, x |-> x > 2)\nmap(t |-> t^2, {1, 2, 3})"],
                    "Pattern rules": ["%ws\ncases({p(1), g(2), p(3)}, p(?x) |-> x^2)\n{p(1), g(2)} /. (p(?x) |-> x^2)"],
                    "Late binding": ["%ws\nk := 5\nc := t |-> t + k\nc(1)\nk := 100\nc(1)"],
                    "As an argument": ["%ws\nsq(x) := x^2\nmap(sq, {1, 2, 3})\nmap((t |-> t^3), {1, 2, 3})"]},
          related=["operators", "subst"], guides=G, setup=S),

    entry("subst", [("subst(e, x -> v, ...)", "e with the rules applied."),
                    ("e @ subst(x -> v, ...)", "the same, written as an option.")],
          module="wolfsymb.script",
          details=["Mathematica: `e /. rules`. Both forms substitute simultaneously. A function rule `A(r) -> 1 - 2 M/r` "
                   "also replaces its derivatives. `@` is the loosest operator but scripts apply `subst` to the expression "
                   "next to it: `x^2 + y @ subst(x -> 3)` is `y + 9`.",
                   "A bare name on the left is the symbol even if it has a value (a warning is printed)."],
          examples={"Basic examples": ["%ws\nsubst(x^2 + y, x -> 3)\nsubst(x^2 + y, x -> 3, y -> 1)\n(x^2 + y) @ subst(x -> 3, y -> 1)"],
                    "Bound names": ["%ws\nx := 5\nx^2 @ subst(x -> 2)"]},
          related=["operators", "lam", "substitute", "replace"], guides=G, setup=S),

    entry("if", [("if(c, a, b)", "a when the condition c is true, b when false."),
                 ("if(c, a)", "a when true, nothing (void) otherwise.")],
          module="wolfsymb.script", aliases=["If"],
          details=["Only the chosen branch is evaluated. The condition is decided by simplification; `if(2 = 2, ...)` "
                   "treats an equation as the question whether both sides are equal.",
                   "Mathematica keeps `If[c, a, b]` unevaluated when c is undecided; here the result is "
                   "`piecewise(a, c, b)`. With no else branch an undecided condition is an error."],
          examples={"Basic examples": ["%ws\nif(1 < 2, a, b)\nif(2 = 2, yes, no)\nif(2 < 1, a)"],
                    "Symbolic conditions": ["%ws\nif(x > 0, 1, 2)\nfib(n) := if(n < 2, n, fib(n - 1) + fib(n - 2))\nfib(10)"]},
          related=["cond", "while", "piecewise"], guides=G, setup=S),

    entry("cond", [("cond(f(x), x > 0) := body", "a definition of f that applies only when the guard holds.")],
          module="wolfsymb.script",
          details=["`cond` only appears on the left of a definition; it is a guard, not Mathematica's `Which`. Clauses "
                   "are tried in order; a call for which no clause matches stays unevaluated.",
                   "A guard that cannot be decided for a symbolic argument does not fire (`h(y)` stays unevaluated). A general clause "
                   "`f(n) := 1` matches every argument, symbolic ones included, so a guarded clause added after it is never reached: "
                   "put guarded clauses first.",
                   "Use `if` to choose between values in an expression."],
          examples={"Basic examples": ["%ws\ncond(root(x), x > 0) := sqrt(x)\ncond(root(x), x < 0) := I sqrt(-x)\nroot(4)\nroot(-4)\nroot(0)"],
                    "Undecided guard": ["%ws\ncond(h(x), x > 0) := 2\nh(3)\nh(-3)\nh(y)"],
                    "General clause": ["%ws\nsgn(0) := 0\nsgn(n) := 1\ncond(sgn(x), x > 0) := 2\nsgn(x)\nsgn(-3)"],
                    "Several arguments": ["%ws\ncond(big(x, y), x > y) := x\ncond(big(x, y), x <= y) := y\nbig(3, 7)\nbig(9, 2)"]},
          related=["if", "operators"], guides=G, setup=S),

    entry("do", [("do[k : a .. b](body)", "evaluates body for k = a, ..., b."),
                 ("do[k : list](body)", "evaluates body for each element of a list.")],
          module="wolfsymb.script", aliases=["Do"],
          details=["Returns nothing. Assignments inside the body update the nearest scope that already binds the name, "
                   "so a loop accumulates into a variable defined before it (or into a `local` of an enclosing `block`). "
                   "The bounds must be numbers; the step is always 1."],
          examples={"Basic examples": ["%ws\ns := 0\ndo[i : 1 .. 4](s := s + i)\ns"],
                    "In a function": ["%ws\nfact(n) := block(local(r := 1), do[k : 1 .. n](r := r k), r)\nfact(5)",
                                      "%ws\nacc := 0\ndo[x : {2, 3, 5}](acc := acc + x^2)\nacc"]},
          related=["while", "block", "table"], guides=G, setup=S),

    entry("while", [("while(c, body)", "evaluates body repeatedly while c is true.")],
          module="wolfsymb.script", aliases=["While"],
          details=["Returns nothing. The condition must be decided; after 10,000,000 iterations the loop stops with an error. "
                   "The body may be omitted."],
          examples={"Basic examples": ["%ws\nn := 10\nwhile(n > 1, n := n/2)\nn"],
                    "Counting": ["%ws\nc := 0\nwhile(c < 3, c := c + 1)\nc"]},
          related=["do", "if"], guides=G, setup=S),

    entry("void", [("void(e1, e2, ...)", "evaluates the arguments in order and returns nothing.")],
          module="wolfsymb.script",
          details=["Mathematica: `e;` (the trailing semicolon). Use it to run a loop or an assignment inside an expression "
                   "without printing a result."],
          examples={"Basic examples": ["%ws\nv := void(1 + 1)\nvoid(q := 3, q + 1)\nq"],
                    "With a loop": ["%ws\ncnt := 0\nvoid(do[k : 1 .. 3](cnt := cnt + k))\ncnt"]},
          related=["do", "block"], guides=G, setup=S),

    entry("table", [("table[k : a .. b](e)", "the list of e for k = a, a+1, ..., b."),
                    ("table[k : list](e)", "the list of e for each element of a list."),
                    ("table[i : ...](table[j : ...](e))", "nested tables give lists of lists.")],
          module="wolfsymb.script", aliases=["Table"],
          details=["Mathematica: `Table[e, {k, a, b}]`; the iterator is written as a binder `[k : a .. b]` before the body. "
                   "The step is 1 (use `table[k : 0 .. 4](k/4)` for other spacings); an empty range gives `{}`.",
                   "The variable is local and is the symbol even when the name has a value. The bounds must be numbers.",
                   "A table with a rule or equation as its body is how relations are generated for `algebra`."],
          examples={"Basic examples": ["%ws\ntable[k : 1 .. 4](k^2)\ntable[k : 0 .. 4](k/4)\ntable[k : 1 .. 0](k)"],
                    "Nested and lists": ["%ws\ntable[i : 1 .. 2](table[j : 1 .. 3](i j))\ntable[x : {a, b, c}](f(x))"],
                    "Scope": ["%ws\nx := 7\ntable[x : 1 .. 3](x)\nx"]},
          related=["sum", "product", "do"], guides=G, setup=S),

    entry("sum", [("sum[k : a .. b](e)", "the sum of e for k = a, ..., b."),
                  ("sum[k : list](e)", "the sum over the elements of a list.")],
          module="wolfsymb.script", aliases=["Sum"],
          details=["Mathematica: `Sum[e, {k, a, b}]`. With numeric bounds the terms are added exactly. Symbolic or infinite "
                   "bounds give closed forms for: polynomial summands (`sum[k : 1 .. n](k^2)`); geometric terms and a polynomial "
                   "times a geometric term (`sum[k : 1 .. n](k 2^k)`); alternating sums (`sum[k : 0 .. inf]((-1)^k/(2 k + 1))` is "
                   "pi/4); and rational summands, by partial fractions and polygamma (`sum[k : 1 .. n](1/(k (k + 1)))` is "
                   "n/(n + 1), `sum[k : 1 .. inf](1/k^2)` is pi^2/6, `sum[k : 1 .. inf](1/k^3)` is zeta(3)).",
                   "Hypergeometric terms (the ratio t(k + 1)/t(k) is rational in k: factorials, binomials, pochhammer, Gamma, "
                   "c^k): the sum from k0 is c pFq(a; b; X) after normalising the start, closed by a summation theorem whose "
                   "preconditions are decided (Chu-Vandermonde, Gauss with Re(c - a - b) > 0, Kummer, Pfaff-Saalschütz, Dixon, "
                   "Dougall's 5F4 and 7F6), then the special cases of `hyperSimplify` (Bessel, exp, sin, ...); otherwise "
                   "the answer is the head (`hypergeometric2F1(a, b, c, z)`, `hypergeometricPFQ(...)`). An infinite sum must "
                   "converge (p <= q, |X| < 1, or the parameter excess decided at |X| = 1). Finite sums with a symbolic bound "
                   "also use Gosper's algorithm (`sum[k : 0 .. n](k factorial(k))` is factorial(n + 1) - 1) and, for definite "
                   "sums sum_k F(n, k), Zeilberger's creative telescoping with boundary terms and Petkovšek's Hyper "
                   "(`sum[k : 0 .. 2 n]((-1)^k binomial(2 n, k)^3)` is (-1)^n (3n)!/(n!)^3, Dixon); a partial sum of a "
                   "convergent series without a closed form is the series minus its tail. Every such closed form is checked: "
                   "exactly at six values of the bound, or numerically against mpmath.",
                   "Sums whose factorial-like arguments depend on m k (m >= 2) use the series multisection with roots of "
                   "unity: `sum[k : 0 .. inf](binomial(n, 3 k))` is (2^n + 2 cos(n pi/3))/3, `sum[k : 0 .. n](k binomial(n, 2 k))` "
                   "is n 2^(n - 3) for n >= 2 (piecewise below); terminating sums that stop at n/2 or (n - 1)/2 by parity "
                   "are summed to infinity or split by parity, (-1)^k binomial(n, 2 k) gives 2^(n/2) cos(pi n/4). Symbols "
                   "declared positive (`assume(n > 0)` in scripts; `summation.closed_sum(..., assume=\"n > 1\")` in Python) decide the convergence conditions "
                   "of the summation theorems (Gauss: Re(c - a - b) > 0). Results with polygamma(1, 1/4) are written with "
                   "Catalan (`sum[k : 0 .. inf]((-1)^k/(2 k + 1)^2)` is Catalan).",
                   "A divergent sum, a pole inside the range or a summand without a closed form is an error that says why "
                   "(the sum diverges; a pole at k = ...; the denominator does not split into linear factors).",
                   "The variable is local. Sums nest, and also appear in index expressions (`sum[j : 0 .. 2](A[i, j] v[j])`)."],
          examples={"Basic examples": ["%ws\nsum[k : 1 .. 100](k)\nsum[k : 1 .. 4](1/k)\nsum[k : {1, 4, 9}](k)"],
                    "Symbolic": ["%ws\nsum[k : 1 .. n](k^2)\nsum[k : 1 .. 3](x^k)\nsum[k : 0 .. 2](sum[j : 0 .. k](j))"],
                    "Closed forms": ["%ws\nsum[k : 1 .. n](k 2^k)\nsum[k : 1 .. n](1/(k (k + 1)))\nsum[k : 0 .. inf](1/2^k)"],
                    "Infinite sums": ["%ws\nsum[k : 1 .. inf](1/k^2)\nsum[k : 1 .. inf](1/k^3)\nsum[k : 0 .. inf]((-1)^k/(2 k + 1))\nsum[k : 0 .. inf]((-1)^(k + 1)/(k + 1))"],
                    "Parity and multisection": ["%ws\nsum[k : 0 .. n](binomial(n, 2 k))\nsum[k : 0 .. inf](binomial(n, 3 k))\n"
                                                "sum[k : 0 .. inf]((-1)^k/(2 k + 1)^2)"],
                    "Hypergeometric terms": ["%ws\nsum[k : 0 .. n](binomial(n, k)^2)\nsum[k : 0 .. n]((-1)^k binomial(n, k)/(k + 1))\n"
                                             "sum[k : 0 .. 2 n]((-1)^k binomial(2 n, k)^3)\nsum[k : 0 .. n](binomial(n + k, k)/2^k)",
                                             "%ws\nsum[k : 0 .. inf](1/(factorial(k) factorial(k + 1)))\n"
                                             "sum[k : 0 .. inf](pochhammer(a, k) pochhammer(b, k)/(pochhammer(c, k) factorial(k)) z^k)\n"
                                             "sum[k : 0 .. inf]((-1)^k/factorial(2 k + 1))\nsum[k : 0 .. n](x^k/factorial(k))"]},
          related=["product", "table", "summation.closed_sum", "hyper_simplify"], guides=G + ["integration"], setup=S),

    entry("product", [("product[k : a .. b](e)", "the product of e for k = a, ..., b."),
                      ("product[k : list](e)", "the product over the elements of a list.")],
          module="wolfsymb.script", aliases=["Product"],
          details=["Mathematica: `Product[e, {k, a, b}]`. With numeric bounds the factors are multiplied; an empty range gives 1. "
                   "With a symbolic upper bound, a rational factor whose numerator and denominator split into linear factors "
                   "over the rationals gives factorials and Pochhammer symbols: `product[k : 1 .. n](k)` is `factorial(n)`, "
                   "`product[k : 1 .. n](k + 1/2)` is `pochhammer(3/2, n)`. Otherwise an error says why."],
          examples={"Basic examples": ["%ws\nproduct[k : 1 .. 5](k)\nproduct[k : 1 .. 0](k)"],
                    "Symbolic body": ["%ws\nproduct[k : 1 .. 3](x + k)\nexpand(product[k : 1 .. 3](x + k))"],
                    "Symbolic bounds": ["%ws\nproduct[k : 1 .. n](k)\nproduct[k : 1 .. n](k + 1/2)"]},
          related=["sum", "table", "summation.closed_product"], guides=G + ["integration"], setup=S),

    entry("lim", [("lim[x -> a](e)", "the limit of e as x approaches a (a may be inf).")],
          module="wolfsymb.script", aliases=["Limit"],
          details=["Mathematica: `Limit[e, x -> a]`. The variable is local and stays the symbol x even if x has a value. "
                   "The result is `Indeterminate` when there is no limit, as for `1/x` at 0 (two-sided)."],
          examples={"Basic examples": ["%ws\nlim[x -> 0](sin(x)/x)\nlim[x -> inf]((1 + 1/x)^x)\nlim[x -> 0](1/x)"],
                    "Bound names": ["%ws\nx := 2\nlim[x -> 1]((x^2 - 1)/(x - 1))"]},
          related=["limit", "series", "sum"], guides=G, setup=S),

    entry("reap", [("reap(e)", "list(value of e, list(list(sown values))), the values passed to sow(x) while e ran.")],
          module="wolfsymb.script", aliases=["Reap"],
          details=["Mathematica: `Reap[e]` with `Sow`. Nested reaps collect separately; the list of sown values is "
                   "`{}` when nothing was sown. A `Null` value is returned for an expression with no value."],
          examples={"Basic examples": ["%ws\nreap(sow(1) + sow(2))\nreap(4)"],
                    "In a loop": ["%ws\nreap(table[k : 1 .. 4](if(k = 2, sow(k^2), k)))"]},
          related=["table", "do"], guides=G, setup=S),

    entry("fderiv", [("fderiv(u, seq(k1, k2, ...), a1, a2, ...)", "the derivative of u of orders k1, k2, ... at the point (a1, a2, ...).")],
          module="wolfsymb.script",
          details=["This is what `u'(0)` and `u''(1)` mean for a one-variable function. `u` may be a defined function or an "
                   "undefined one (a symbolic derivative at the point is returned). One order is needed per argument."],
          examples={"Basic examples": ["%ws\nu(x) := x^3\nfderiv(u, seq(1), 2)\nfderiv(u, seq(2), 2)"],
                    "Undefined function": ["%ws\nfderiv(w, seq(2), 0)\nw''(0)"]},
          related=["diff"], guides=G, setup=S),

    entry("block", [("block(s1, s2, ..., result)", "evaluates the statements in a new local scope; the value of the last.")],
          module="wolfsymb.script", aliases=["Module"],
          details=["Lexical scoping, as Mathematica's `Module` (not `Block`; for that see `dynamicBlock`). Names declared with "
                   "`local(...)` live in the block. An assignment to another name updates the nearest scope that binds it, "
                   "else the global if it is bound there, else creates a name local to the block.",
                   "Functions defined inside a block are local to it."],
          examples={"Basic examples": ["%ws\ng := 1\nblock(g := g + 1, tmp := 5, g + tmp)\ng\ntmp"],
                    "Local names": ["%ws\nx := 10\nblock(local(x := 1, y), x + 1)\nx\nblock(local(g := 100), g := g + 1, g)"],
                    "In a function": ["%ws\nfact(n) := block(local(r := 1), do[k : 1 .. n](r := r k), r)\nfact(5)"]},
          related=["local", "dynamicBlock", "do"], guides=G, setup=S),

    entry("local", [("local(a, b := 1, ...)", "declares names local to the enclosing block, optionally with initial values.")],
          module="wolfsymb.script",
          details=["Only valid inside `block(...)`. A name without a value is a plain symbol there. Mathematica: the variable "
                   "list `{a, b = 1}` of `Module`."],
          examples={"Basic examples": ["%ws\nx := 10\nblock(local(x := 1), x + 1)\nx"],
                    "Symbolic local": ["%ws\nblock(local(y), y^2 + 1)"]},
          related=["block", "dynamicBlock"], guides=G, setup=S),

    entry("dynamicBlock", [("dynamicBlock(local(x := v, y), body...)", "evaluates the body with the globals x, y temporarily given the values, restoring them afterwards.")],
          module="wolfsymb.script", aliases=["Block"],
          details=["Mathematica's `Block`: dynamic scope. While the body runs, functions defined elsewhere that read the "
                   "global x see v, unlike `block(local(...))`. The old bindings come back afterwards, also after an error. "
                   "A name without a value becomes a symbol again for the duration. The values are evaluated first.",
                   "The converter maps `Block` to this form."],
          examples={"Basic examples": ["%ws\ng := 2\ndynamicBlock(local(g := 7), g)\ng"],
                    "Dynamic versus lexical": ["%ws\na := 1\nk(y) := y + a\ndynamicBlock(local(a := 10), k(0))\nblock(local(a := 10), k(0))\nk(0)"]},
          related=["block", "local"], guides=G, setup=S),

    entry("with", [("obj with (a := v, ...)", "a copy of the object with fields replaced.")],
          module="wolfsymb.script",
          details=["Objects are immutable; `with` makes a new object and keeps every cached member that reads no changed field. "
                   "It also works on a Python dataclass (via `dataclasses.replace`). Mathematica's `With` (constants substituted in a body) "
                   "is `e @ subst(...)` here.",
                   "`with` binds just above `:=`."],
          examples={"Basic examples": ["%ws\n" + PAIR + "p := Pair(a := 3, b := 4)\nq := p with (b := 5)\nq::ratio\np::ratio"],
                    "Caches are kept": ["%ws\n" + SQ + "p := Sq(a := 3, b := 4)\np::sa\np::sb\ncached(p)\ncached(p with (a := 6))\ncached(p with (b := 2))"]},
          related=["class", "cached", "fields"], guides=G, setup=S),

    entry("module", [('module("file.ws")', "runs another script and returns its exports as a namespace.")],
          module="wolfsymb.script",
          details=["`mech := module(\"mech.ws\")`, then `mech::T(v)`, `mech::m`. The file runs once per importing run, in its own "
                   "interpreter: its top-level names never leak into the importer, and its checks must pass. Exported "
                   "functions bring the values they depend on out of sight (as isolated definitions). Paths are relative to the "
                   "importing file (else the working directory); circular imports are errors. Symbols are shared: `x` in "
                   "the module is the importer's `x`.",
                   "By default every top-level name is exported; `export(...)` in the module restricts them. "
                   "`members(mech)` lists the exports. Not Mathematica's `Module` (for that see `block`)."],
          examples={"Basic examples": ["%ws\nmech := module(\"mech.ws\")\nmech::T(3)\nmech::m\nmembers(mech)"],
                    "Not leaking": ["%ws\nmech := module(\"mech.ws\")\nm\nhelper"]},
          related=["import", "export", "block"], guides=G, setup=SF),

    entry("import", [('import("file.ws", T, E)', "binds the names T and E from the module here."),
                     ('import("file.ws")', "binds every exported name.")],
          module="wolfsymb.script",
          details=["The module runs once; only the named exports are bound, and an imported function keeps its own "
                   "dependencies (T below still uses the module's m = 2). Names that are not exported are an error."],
          examples={"Basic examples": ["%ws\nimport(\"mech.ws\", T)\nT(2)\nm"],
                    "All exports": ["%ws\nimport(\"consts.ws\")\na\nb"]},
          related=["module", "export"], guides=G, setup=SF),

    entry("export", [("export(a, b)", "in a module file, the names it exports when imported.")],
          module="wolfsymb.script",
          details=["Without `export` every top-level name is exported. Put it anywhere in the file; later exports replace "
                   "earlier ones. Every exported name must be defined."],
          examples={"Basic examples": ["%ws\nmechx := module(\"mechx.ws\")\nmembers(mechx)\nmechx::T(3)"],
                    "Compared with all names": ["%ws\nmech := module(\"mech.ws\")\nmembers(mech)",
                                                "# mechx.ws ends with export(T, m), so helper is hidden; mech.ws has no export line."]},
          related=["module", "import"], guides=G, setup=SF),

    entry("load", [('load("file")', "restores an object saved with save.")],
          module="wolfsymb.script",
          details=["The class must be defined under the same name; cached members are restored too, and are recomputed "
                   "(with a warning) if the class definition changed since. The path is relative to the working directory."],
          examples={"Basic examples": ["%ws\n" + PAIR + "p := Pair(a := 3, b := 4)\np::ratio\nsave(p, \"p.json\")\nr := load(\"p.json\")\ncached(r)\nr = p"],
                    "Fields": ["%ws\n" + PAIR + "save(Pair(a := 1, b := 8), \"q.json\")\nfields(load(\"q.json\"))"]},
          related=["save", "class", "cached"], guides=G, setup=SF),

    entry("cached", [("cached(obj)", "the list of members of the object that have been computed.")],
          module="wolfsymb.script",
          details=["Properties are computed on first use and cached for the object's life; methods are memoised per arguments. "
                   "`cached` shows which were computed; after `with`, caches of members unaffected by the change carry over."],
          examples={"Basic examples": ["%ws\n" + PAIR + "p := Pair(a := 3, b := 4)\ncached(p)\np::ratio\ncached(p)"],
                    "After with": ["%ws\n" + SQ + "p := Sq(a := 3, b := 4)\np::sa\np::sb\ncached(p with (b := 5))"]},
          related=["class", "with", "fields"], guides=G, setup=S),

    entry("fields", [("fields(obj)", "the fields of the object as a list of rules a -> value.")],
          module="wolfsymb.script",
          details=["Also works for a Python dataclass registered with `@wolfsymb.script_class`."],
          examples={"Basic examples": ["%ws\n" + PAIR + "p := Pair(a := 3, b := 4)\nfields(p)\nfields(Pair(7))"],
                    "Defaults": ["%ws\n" + PAIR + "p := Pair(a := 3)\nfields(p)\nfields(p with (b := 9))"]},
          related=["class", "members", "with"], guides=G, setup=S),

    entry("members", [("members(C)", "the members (properties and methods) of a class, an object's class or a module.")],
          module="wolfsymb.script",
          details=["Fields are not included (see `fields`). For a module the exported names are listed in order."],
          examples={"Basic examples": ["%ws\n" + PAIR + "members(Pair)\np := Pair(a := 1)\nmembers(p)"],
                    "Modules": ["%ws\nmech := module(\"mech.ws\")\nmembers(mech)"]},
          related=["class", "fields", "module"], guides=G, setup=SF),

    entry("save", [('save(obj, "file")', "writes an object's fields and cached members to a JSON file.")],
          module="wolfsymb.script",
          details=["Expressions are stored in canonical CBOR inside the JSON. Restore with `load`. Only script objects can "
                   "be saved. The path is relative to the working directory."],
          examples={"Basic examples": ["%ws\n" + PAIR + "p := Pair(a := 3, b := 4)\np::ratio\nsave(p, \"p.json\")\nload(\"p.json\")"],
                    "Without caches": ["%ws\n" + PAIR + "save(Pair(a := 2, b := 5), \"r.json\")\ncached(load(\"r.json\"))"]},
          related=["load", "class"], guides=G, setup=SF),

    entry("get", [("get(d, k)", "the value stored under the key k in a table of coefficients.")],
          module="wolfsymb.script",
          details=["`powerRecurrence(eq, y(x))` returns such a table keyed by the shift of the power (e.g. -2, 0). "
                   "Mathematica: `Lookup` / `assoc[key]`. A missing key is an error."],
          examples={"Basic examples": ["%ws\neq := diff[x, x](y(x)) + y(x) = 0\nrec := powerRecurrence(eq, y(x))\nrec\nget(rec, 0)\nget(rec, -2)"],
                    "Use in a derivation": ["%ws\neq := diff[x, x](y(x)) - x y(x) = 0\nrec := powerRecurrence(eq, y(x))\nsolve(get(rec, -2) = 0, m)"]},
          related=["power_recurrence", "solve"], guides=G, setup=S),

    entry("at", [("v[i]", "element i of a list (indices from 0)."),
                 ("A[i, j]", "element (i, j) of a nested list.")],
          module="wolfsymb.script", aliases=["Part"],
          details=["Mathematica's `v[[i]]` counts from 1; scripts count from 0 in `v[i]`. The function forms `part(...)` and "
                   "`setPart(...)` count from 1. A repeated index name is summed (Einstein summation, see `indexRange`)."],
          examples={"Basic examples": ["%ws\nv := {10, 20, 30}\nv[0]\nv[2]\nA := {{1, 2}, {3, 4}}\nA[1, 0]"],
                    "Part versus index": ["%ws\nv := {10, 20, 30}\npart(v, 1)\nv[0]"]},
          related=["setPart", "indexRange"], guides=G, setup=S),

    entry("print", [("print(e, ...)", "prints the values, one per line, indented.")],
          module="wolfsymb.script", aliases=["Print"],
          details=["Strings print without quotes. A bare expression statement prints its value too; `print` is for "
                   "intermediate output inside blocks, loops and functions. Identical to `show`."],
          examples={"Basic examples": ["%ws\nprint(x^2)\nprint(\"a note\", {1, 2})"],
                    "In a loop": ["%ws\ndo[k : 1 .. 3](print(k^2))"]},
          related=["show", "do"], guides=G, setup=S),

    entry("show", [("show(e, ...)", "prints the values, one per line, indented.")],
          module="wolfsymb.script",
          details=["The same as `print`; for an isolated function it is also how the definition with its imports is displayed."],
          examples={"Basic examples": ["%ws\ng := 2\nshow(g, q > 0)\nshow({1, 2}, \"text\")"],
                    "In a block": ["%ws\nblock(local(t := 3), show(t^2), t)"]},
          related=["print"], guides=G, setup=S),

    entry("lieAlgebra", [("lieAlgebra({g1, g2, ...}, (i, j) |-> bracket)", "the universal enveloping algebra (PBW order) of the Lie algebra with [g_i, g_j] = bracket(i, j).")],
          module="wolfsymb.script",
          details=["Indices start at 0; only the pairs i < j are asked and the rest follows by antisymmetry. While the "
                   "bracket function runs, the generator names are plain symbols. Afterwards the names are bound to the "
                   "generators, as with `algebra`, and `comm` computes in the algebra."],
          examples={"so(3)": ["%ws\nso3 := lieAlgebra({Lx, Ly, Lz}, (i, j) |-> I sum[k : 0 .. 2](epsilon(i, j, k) part({Lx, Ly, Lz}, k + 1)))\ncomm(Lx, Ly)\ncomm(Ly, Lz)"],
                    "sl(2)": ["%ws\nsl2 := lieAlgebra({e, f, h}, (i, j) |-> part({{0, h, -2 e}, {0, 0, 2 f}, {0, 0, 0}}, i + 1, j + 1))\ncomm(e, f)\ncomm(h, e)"]},
          related=["lie_algebra", "algebra"], guides=G, setup=S),

    entry("indices", [("indices(L, a, b, c)", "binds the names to index labels of the index space L.")],
          module="wolfsymb.script",
          details=["`L := indexSpace(\"L\", 4)` makes the space; the labels are used in tensor expressions such as `g(a, -a)` "
                   "(a minus sign lowers the index). See `tensorReduce` for contraction."],
          examples={"Basic examples": ["%ws\nL := indexSpace(\"L\", 4)\nindices(L, a, b, c)\ng := metricTensor(L)\ntensorReduce(g(a, -a))\ntensorReduce(g(a, b) g(-b, c))"],
                    "Symmetric tensor": ["%ws\nL := indexSpace(\"L\", 3)\nindices(L, a, b)\nh := tensorHead(\"h\", {L, L}, symmetric(2))\ntensorReduce(h(a, b) - h(b, a))"]},
          related=["index_space", "indexRange"], guides=G, setup=S),

    entry("indexRange", [("indexRange(n, i, j, ...)", "the named indices run over 0 .. n-1 in Einstein sums."),
                         ("indexRange(n)", "the default range for indices not otherwise determined.")],
          module="wolfsymb.script",
          details=["In `v[i] v[i]` a repeated index that does not appear on the left of `:=` is summed over its range, which is "
                   "the length of the list it addresses unless declared. `n` may be written `0 .. n-1`; "
                   "`E[i : 3] := ...` declares a range locally."],
          examples={"Basic examples": ["%ws\nindexRange(3, i, j)\nv := {1, 2, 3}\nM := {{1, 0, 0}, {0, 2, 0}, {0, 0, 3}}\nv[i] v[i]\nM[i, i]"],
                    "Defining components": ["%ws\nv := {1, 2, 3}\nw[i : 3] := v[i] v[i]\nw"]},
          related=["at", "indices", "sum"], guides=G, setup=S),
]
