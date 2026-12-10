"""Reference sources: expressions, syntax, contexts, structure, equivalence, budgets, errors, interchange."""

from build_reference import entry

SETUP = 'x, y, z = symbols("x y z")\nf = function("f", 1)\n'
G = ["core"]

GUIDE = dict(
    name="core",
    title="Expressions, syntax and contexts",
    summary="""
The scalar kernel: immutable, hash-consed expressions over exact numbers in Q(i), built through
the L0 normal form; contexts and function heads; text in the FacetIR projections, Mathematica
syntax and LaTeX; deterministic CBOR serialisation and digests; structural access, substitution
and replacement; tri-state equivalence; time budgets and interrupts; the error taxonomy; and
interchange with SymPy and FORM.
""",
    sections=[
        ("Building expressions", ["symbol", "symbols", "function", "FunctionHead", "add", "mul", "Expr",
                                  "canonical"]),
        ("Numbers and constants", ["number", "rational", "I", "pi", "E", "EulerGamma", "oo", "zoo",
                                   "Indeterminate"]),
        ("Contexts", ["Context", "context", "default_context", "import_"]),
        ("Text, Mathematica, LaTeX and serialisation", ["parse", "to_text", "to_mathematica", "from_mathematica",
                                                        "latex", "set_syntax", "get_syntax", "syntax",
                                                        "serialize", "deserialize", "digest"]),
        ("Structure and inspection", ["Expr.kind", "Expr.args", "Expr.head", "Expr.to_python", "free_symbols",
                                      "terms", "term_count", "leaf_count", "describe", "stats", "subexpr"]),
        ("Substitution and rewriting", ["substitute", "replace", "replace_at", "rebuild"]),
        ("Equality and equivalence", ["equivalent", "Unknown"]),
        ("Budgets, interrupts and threads", ["budget", "Budget", "time_limit", "memory_limit", "resident_memory", "interrupt_all", "abort", "set_threads",
                                             "get_threads", "capabilities"]),
        ("Errors", ["errors"]),
        ("Help and documentation", ["help", "info", "names", "search", "options", "guide", "explain"]),
        ("Interchange with SymPy and FORM", ["to_sympy", "from_sympy", "to_form", "from_form"]),
    ],
    tutorial="""
```python
from wolfsymb import *
x, y = symbols("x y")                     # symbols are interned: symbol("x") == x
f = function("f", 1)                      # a typed user function head
e = (x + 1)**2 / (y - 2) + sin(x) * pi    # built through the L0 normal form (no expansion)
to_text(e, "core")                        # FacetIR Core projection (S-expression)
to_mathematica(e)                         # 'Pi*Sin[x] + (x + 1)^2/(y - 2)'
parse("x^2 + sin(x)") == x**2 + sin(x)    # True: parsing applies L0 only
substitute(e, {x: 0, y: 3})               # simultaneous, symbols only
equivalent((x + 1)**2, x**2 + 2*x + 1)    # True / False (with a witness) / Unknown
deserialize(serialize(e)) == e            # deterministic CBOR round trip
with time_limit(1.0):                     # cooperative time budget
    expand((x + y + 1)**20)
```
""",
)

# --------------------------------------------------------------------------- shared texts

INTERN_CREDITS = """
- Hash-consing (maximal sharing of structurally equal nodes): A. P. Ershov, *On programming of
  arithmetic operations*, Commun. ACM 1 (1958); E. Goto, *Monocopy and associative algorithms in an
  extended Lisp*, Univ. Tokyo TR 74-03 (1974); J.-C. Filliâtre, S. Conchon, *Type-safe modular
  hash-consing*, ML Workshop 2006, [doi:10.1145/1159876.1159880](https://doi.org/10.1145/1159876.1159880).
  WolfSymb interns every node in a sharded hash table of its context, with reference counts (a node
  is freed when its last reference goes).
- Node hashes are seedless and address-free (FNV-1a for strings, a SplitMix64-style finaliser for
  mixing: G. L. Steele, D. Lea, C. H. Flood, *Fast splittable pseudorandom number generators*,
  OOPSLA 2014, [doi:10.1145/2660193.2660195](https://doi.org/10.1145/2660193.2660195)), so they are
  identical across runs and machines.
"""

ORDER_CREDITS = """
- The canonical order depends only on node kind, names, numeric values and structure (never on
  addresses, hash values or declaration order). Terms of a sum are sorted graded-lexicographically,
  highest total degree first (the graded orders of D. Cox, J. Little, D. O'Shea, *Ideals, Varieties,
  and Algorithms*, Springer).
- A cheap normal form applied by every constructor is the classical *automatic simplification* of
  computer algebra systems (J. S. Cohen, *Computer Algebra and Symbolic Computation: Elementary
  Algorithms*, A K Peters 2002).
- Exact numbers are pairs of reduced FLINT rationals (`fmpq`): [FLINT](https://flintlib.org),
  W. B. Hart et al.; integer radicands are split with FLINT's `fmpz_factor`.
"""

FACET_CREDITS = """
- Syntax: FacetIR, [github.com/vanbaalon/facet-ir](https://github.com/vanbaalon/facet-ir), with its
  Surface, Strict, Core (S-expression) and Object (JSON) projections. WolfSymb has no syntax of its own.
"""

MMA_CREDITS = """
- Mathematica syntax: the Wolfram Language
  [InputForm](https://reference.wolfram.com/language/ref/InputForm.html) and
  [FullForm](https://reference.wolfram.com/language/ref/FullForm.html) (Wolfram Research).
"""

CBOR_CREDITS = """
- CBOR: C. Bormann, P. Hoffman, *Concise Binary Object Representation (CBOR)*,
  [RFC 8949](https://www.rfc-editor.org/rfc/rfc8949) (2020), with deterministic encoding
  (§4.2: shortest-form integers and lengths) and bignum tags 2 and 3 (§3.4.3) for large integers.
- Nodes are written in post-order (children before parents) with backward references, so the shared
  DAG produced by hash-consing is preserved.
"""

SYMPY_CREDITS = """
- [SymPy](https://www.sympy.org): A. Meurer et al., *SymPy: symbolic computing in Python*, PeerJ
  Comput. Sci. 3:e103 (2017), [doi:10.7717/peerj-cs.103](https://doi.org/10.7717/peerj-cs.103).
  SymPy is an optional dependency, imported only when these functions are called.
"""

FORM_CREDITS = """
- [FORM](https://www.nikhef.nl/~form/): J. A. M. Vermaseren, *New features of FORM*,
  [arXiv:math-ph/0010025](https://arxiv.org/abs/math-ph/0010025) (2000); J. Kuipers, T. Ueda,
  J. A. M. Vermaseren, J. Vollinga, *FORM version 4.0*, Comput. Phys. Commun. 184 (2013),
  [arXiv:1203.6543](https://arxiv.org/abs/1203.6543).
"""

ERROR_TABLE = """
| Class | Code | Also a | Raised when |
|---|---|---|---|
| `WolfSymbError` | `E_UNKNOWN` | `Exception` | base class of all of them |
| `ParseError` | `E_PARSE` | `ValueError` | text cannot be read (`parse`, `from_mathematica`) |
| `DeserializationError` | `E_DESERIALIZATION` | `ValueError` | malformed or oversized CBOR data |
| `ArityError` | `E_ARITY` | `TypeError` | wrong number of arguments to a head |
| `DeclarationConflictError` | `E_DECLARATION_CONFLICT` | `ValueError` | a head re-declared with another arity, an invalid or protected name |
| `AssumptionError` | `E_ASSUMPTION` | `ValueError` | unknown or contradictory symbol assumptions |
| `ContextMismatchError` | `E_CONTEXT_MISMATCH` | `ValueError` | expressions from different contexts combined |
| `ExactnessError` | `E_EXACTNESS` | `TypeError` | a float or complex (Python, FacetIR or Mathematica literal) |
| `DivisionByZeroError` | `E_DIVISION_BY_ZERO` | `ZeroDivisionError` | division by zero, `0^(-n)`, a zero divisor |
| `UnsupportedDomainError` | `E_UNSUPPORTED_DOMAIN` | `ValueError` | an operation outside the implemented domain |
| `UnsupportedInterchangeError` | `E_UNSUPPORTED_INTERCHANGE` | `ValueError` | FacetIR/Mathematica heads outside the vocabulary, unknown projections |
| `ConventionRequiredError` | `E_CONVENTION_REQUIRED` | `ValueError` | an operation needs a context convention |
| `NumericalPrecisionError` | `E_NUMERICAL_PRECISION` | `ArithmeticError` | ball arithmetic cannot reach the requested accuracy |
| `BudgetExceeded` | `E_BUDGET` | — | base of the budget errors; `.partial` holds a valid partial result or `None` |
| `ExpansionBudgetExceeded` | `E_BUDGET_EXPANSION` | `BudgetExceeded` | `expand` would exceed its term budget |
| `NodeBudgetExceeded` | `E_BUDGET_NODES` | `BudgetExceeded` | a result has more distinct DAG nodes than `Budget.nodes`; `.partial` is that result |
| `TimeBudgetExceeded` | `E_BUDGET_TIME` | `BudgetExceeded` | a `time_limit` ran out, or `interrupt_all` was called |
| `InternalError` | `E_INTERNAL` | — | a kernel invariant failed (a bug: please report it) |
"""

TEXT_REL = ["parse", "to_text", "to_mathematica", "from_mathematica", "latex", "set_syntax"]
STRUCT_REL = ["Expr", "Expr.args", "subexpr", "replace_at", "rebuild", "terms"]
BUDGET_REL = ["time_limit", "budget", "Budget", "interrupt_all", "errors", "expand"]

ENTRIES = [
    # ======================================================================= building expressions
    entry("symbol", [("symbol(name)", "the scalar symbol called `name` in the default context."),
                     ("symbol(name, context=ctx)", "the symbol in the context `ctx`."),
                     ("symbol(name, real=True, positive=True, ...)", "a symbol with assumptions.")],
          details=[
              "A symbol is identified by (name, assumptions, context): calling `symbol` twice with the same "
              "data gives the same interned node, so `symbol(\"x\") == symbol(\"x\")` and the hashes agree.",
              "Names match `[A-Za-z][A-Za-z0-9]*`. The underscore is reserved for FacetIR indices (`a_k`), and "
              "`I`, `pi`, `inf` and `EulerGamma` are protected; both raise `DeclarationConflictError`.",
              "Assumptions: `real`, `positive`, `negative`, `nonnegative`, `nonzero`, `integer`, each given as "
              "`=True` (negated assumptions are not supported). They are closed under implication "
              "(`positive` adds `real`, `nonzero`, `nonnegative`; `negative` adds `real`, `nonzero`; "
              "`nonnegative` and `integer` add `real`). Contradictory or unknown assumptions raise `AssumptionError`.",
              "Symbols with different assumptions are different symbols: `symbol(\"x\", real=True) != symbol(\"x\")`.",
              "The L0 normal form does not use assumptions (`sqrt(a^2)` stays for positive `a`); in v0.1 they are "
              "read only by `limit`, to fix the sign of a lone symbol coefficient.",
              "Mathematica: `Symbol[\"x\"]`; assumptions correspond to `$Assumptions`-style facts attached to the symbol.",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["a = symbol('a')\na**2 + 1", "symbol('x') == x"],
              "Scope": ["# Assumptions are closed under implication:",
                        "symbol('p', positive=True) == symbol('p', positive=True, real=True, nonzero=True)",
                        "# ... and are part of the identity:",
                        "symbol('p', positive=True) == symbol('p')",
                        "# A symbol in another context:",
                        "symbol('x', context=context(metric='mostly-minus')).context.conventions"],
              "Applications": ["# The sign of a positive symbol decides a limit:",
                               "a = symbol('a', positive=True)\nlimit(a*x, x, oo)",
                               "limit(y*x, x, oo)"],
              "Properties and relations": ["# symbols() makes several at once:",
                                           "symbols('a b c') == (symbol('a'), symbol('b'), symbol('c'))"],
              "Possible issues": ["# raises\nsymbol('a_k')",
                                  "# raises\nsymbol('pi')",
                                  "# raises\nsymbol('t', positive=True, negative=True)",
                                  "# The name E is not protected: symbol('E') is a plain symbol, while the constant E is exp(1):",
                                  "symbol('E') == E",
                                  "# Assumptions do not simplify L0 forms:",
                                  "a = symbol('a', positive=True)\nsqrt(a**2)"],
          },
          algorithms=INTERN_CREDITS,
          related=["symbols", "function", "context", "Expr", "free_symbols", "substitute"],
          guides=G),

    entry("symbols", [("symbols(\"x y z\")", "a tuple of symbols, in the order given (spaces or commas separate names)."),
                      ("symbols(names, context=ctx, **assumptions)", "the symbols in `ctx`, all with the same assumptions.")],
          details=["Equivalent to `tuple(symbol(n, context, **assumptions) for n in names.split())`, with commas "
                   "accepted as separators.",
                   "A single name still returns a tuple: `(t,) = symbols(\"t\")`.",
                   "SymPy: `symbols(\"x y z\")`; Mathematica has no equivalent (symbols exist on first use)."],
          examples={
              "Basic examples": ["a, b, c = symbols('a b c')\n(a + b)*c"],
              "Scope": ["symbols('u,v, w')", "n, m = symbols('n m', integer=True)\nn.assumptions == m.assumptions",
                        "symbols('t')"],
              "Possible issues": ["# raises\nsymbols('x1 x_2')"],
          },
          algorithms=INTERN_CREDITS,
          related=["symbol", "function", "Expr"],
          guides=G),

    entry("function", [("function(name, arity)", "the user function head `name` taking `arity` arguments (default context)."),
                       ("function(name, arity, context=ctx)", "the head declared in the context `ctx`.")],
          details=[
              "A head is identified by name and arity. Re-declaring with the same arity returns the same head; a "
              "different arity raises `DeclarationConflictError`. The arity must be non-negative; calling the head "
              "with another number of arguments raises `ArityError`.",
              "Built-in names return the built-in head: `exp`, `log`, `sin`, `cos`, `tan`, `sinh`, `cosh`, `tanh`, "
              "`asin`, `acos`, `atan`, `asinh`, `acosh`, `atanh`, `Gamma`, `zeta`, `polygamma` (arity 2). Their "
              "arity is fixed. The variadic heads `mzv`, `eta`, `hpl`, `mpl` and `ncmul` return the variadic head.",
              "Function names follow the symbol rule `[A-Za-z][A-Za-z0-9]*`.",
              "Calling a head returns an `Expr` (a `call` node); Python ints and `Fraction`s are converted, floats "
              "raise `ExactnessError`. Only arity checks and the exact L0 rules of built-ins apply: user "
              "functions are never evaluated.",
              "Derivatives of user functions are heads too (`Derivative[n1, ..., nk][f]`), printed in FacetIR as "
              "`diff[x](f(x))` when the arguments are distinct symbols and `fderiv(f, seq{...}, args...)` otherwise.",
              "`parse` declares unknown function names automatically (unless `strict=True`).",
              "Mathematica: a symbol used as a head, `f[x]`; SymPy: `Function(\"f\")`.",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["phi = function('phi', 2)\nphi(x, y**2) + f(x)", "diff(f(x**2), x)"],
              "Scope": ["# A head of arity 0:", "function('c0', 0)()",
                        "# Built-in names give the built-in head (with its L0 rules):",
                        "function('sin', 1)(-x)",
                        "# A derivative at a non-symbol argument:",
                        "substitute(diff(f(x), x), {x: 0})"],
              "Properties and relations": ["function('f', 1) is f", "f.name, f.arity, f.is_builtin"],
              "Possible issues": ["# raises\nf(x, y)", "# raises\nfunction('f', 2)", "# raises\nfunction('exp', 2)",
                                  "# User functions are not evaluated, even at numbers:", "f(0) + f(0)"],
          },
          algorithms=INTERN_CREDITS,
          related=["FunctionHead", "symbol", "parse", "diff", "Expr.head"],
          guides=G),

    entry("FunctionHead", [("FunctionHead", "the class of function heads returned by `function`; calling one builds a call."),
                           ("h(a1, ..., an)", "the expression h(a1, …, an) (arity checked, L0 applied).")],
          details=[
              "Attributes: `name` (str), `arity` (int; −1 for the variadic heads `mzv`, `eta`, `hpl`, `mpl`, "
              "`ncmul`), `is_builtin` (bool) and `orders` (the derivative orders, an empty list for an underived head).",
              "Heads are not constructed directly: use `function(name, arity)`, or read `e.head` of a call.",
              "Heads are compared by identity; re-declaring returns the same object.",
              "The context of the result is that of the first `Expr` argument (the default context if there is none).",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["f", "f(x).head is f"],
              "Scope": ["d = diff(f(x), x).head\nd.name, d.orders", "sin(x).head.is_builtin", "zeta(3, 5).head.arity"],
          },
          related=["function", "Expr.head", "diff"],
          guides=G),

    entry("add", [("add(t1, t2, ...)", "the sum of the terms in one step."),
                  ("add(iterable)", "the sum of the items of a list, tuple or generator.")],
          details=[
              "Builds the sum with one L0 normalisation: flattening, combining like terms and sorting happen "
              "once. Python's `sum()` adds one term at a time and is quadratic in the number of terms.",
              "Items may be expressions, Python ints or `Fraction`s; floats raise `ExactnessError`.",
              "`add()` is 0. The optional `context=` is used for numeric items when no expression fixes it.",
              "No expansion is done: `add` only applies L0 (see `canonical`). Mathematica: `Plus[t1, t2, ...]`.",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["add(x, 2*y, 3, x)", "add(x**k / (k + 1) for k in range(5))"],
              "Scope": ["add()", "add([Fraction(1, 2), x])"],
              "Applications": ["# Building a large sum in one step:",
                               "s = add((x + k)**2 for k in range(2000))\nterm_count(s)"],
              "Properties and relations": ["add(x, y, z) == x + y + z", "add(x, 2*(x + y)) == 3*x + 2*y"],
              "Possible issues": ["# raises\nadd(x, 0.5)"],
          },
          algorithms=ORDER_CREDITS,
          related=["mul", "canonical", "expand", "terms", "term_count"],
          guides=G),

    entry("mul", [("mul(f1, f2, ...)", "the product of the factors in one step."),
                  ("mul(iterable)", "the product of the items of a list, tuple or generator.")],
          details=[
              "One L0 normalisation of the whole product: numbers fold into the coefficient, equal bases combine "
              "(`x^a x^b → x^(a+b)`, `exp(a) exp(b) → exp(a+b)`), a zero factor gives 0.",
              "There is no distribution: `mul(2, x + y)` stays a product. Use `expand` to distribute.",
              "`mul()` is 1. Mathematica: `Times[f1, f2, ...]`.",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["mul(x, y, x, 3)", "mul(x + k for k in range(4))"],
              "Scope": ["mul()", "mul(exp(x), exp(y), 2)"],
              "Properties and relations": ["mul(2, x + y) == 2*(x + y)", "expand(mul(x + 1, x - 1))"],
          },
          algorithms=ORDER_CREDITS,
          related=["add", "canonical", "expand"],
          guides=G),

    entry("Expr", [("Expr", "the class of WolfSymb expressions: immutable, hash-consed nodes of one context."),
                   ("a + b, a - b, a * b, a / b, a ** b, -a", "arithmetic, through the L0 normal form.")],
          details=[
              "Node kinds (`e.kind`): `number` (exact elements of Q(i)), `constant` (π, γ_E), `symbol`, `call` "
              "(head and arguments), `pow`, `mul` and `add`. The constant e is the call `exp(1)`.",
              "Every operation returns a new `Expr` built through L0 (see `canonical`); nothing is ever mutated.",
              "`==` is L0 structural equality: a `bool`, consistent with `hash`, so expressions work as dict keys "
              "and set members. Mathematical equality is decided by `equivalent`.",
              "`bool(e)` raises `TypeError` (the truth value of an expression is ambiguous); `^` raises "
              "`TypeError` (use `**`); comparisons `<`, `>` are not defined.",
              "Python ints and `Fraction`s are converted on the fly; floats and complex numbers raise "
              "`ExactnessError` in arithmetic and compare unequal with `==`.",
              "Attributes: `kind`, `args`, `children`, `context`, `name` (symbols and calls), `head` (calls), "
              "`assumptions` (symbols, a bit mask); methods `is_number()`, `is_symbol()`, `to_python()`, `int(e)`.",
              "`repr` and `str` print in the current syntax (FacetIR Surface by default, see `set_syntax`); in "
              "Jupyter, `_repr_latex_` renders LaTeX.",
              "Expressions pickle and copy (through `serialize`, so the context travels with them): "
              "`pickle.dumps(e)`, `copy.deepcopy(e)`; use `import_` to move an expression to another context.",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["e = (x + 1)**2 / (y - 2) + sin(x)\ne", "e.kind, e.args"],
              "Scope": ["x + 2*(x + y)", "2*(x + y)", "sqrt(12), sqrt(-1)", "{x: 1, symbol('x'): 2}"],
              "Properties and relations": ["# == is structural; equivalent decides mathematical equality:",
                                           "(x + 1)**2 == x**2 + 2*x + 1", "equivalent((x + 1)**2, x**2 + 2*x + 1)"],
              "Possible issues": ["# raises\nbool(x)", "# raises\nx^2", "# raises\nx + 0.5",
                                  "# A float is never equal to an expression:", "number(2) == 2.0"],
          },
          algorithms=INTERN_CREDITS + ORDER_CREDITS,
          related=["Expr.kind", "Expr.args", "Expr.head", "Expr.to_python", "canonical", "equivalent", "Context"],
          guides=G),

    entry("Expr.kind", [("e.kind", "the node kind of `e`: \"number\", \"constant\", \"symbol\", \"call\", \"pow\", \"mul\" or \"add\".")],
          details=["The kind of the root node after L0. A negative term such as `-x` is a `mul` (coefficient −1).",
                   "`e.is_number()` and `e.is_symbol()` test the two atomic kinds most often needed.",
                   "Mathematica: `Head[e]` (with `Plus`, `Times`, `Power`, `Integer`, `Rational`, `Complex`, `Symbol`)."],
          setup=SETUP,
          examples={
              "Basic examples": ["[t.kind for t in (number(3), I, pi, x, sin(x), x**2, 2*x, x + 1)]"],
              "Scope": ["(-x).kind, E.kind", "(1 + I).is_number(), x.is_symbol()"],
          },
          related=["Expr", "Expr.args", "Expr.head", "describe"],
          guides=G),

    entry("Expr.args", [("e.args", "the list of direct subexpressions of `e`, in canonical order."),
                        ("e.children", "the non-numeric operands only (without the coefficient of a product or the constant of a sum).")],
          details=[
              "`add`: the numeric constant first (if nonzero), then each term with its coefficient. `mul`: the "
              "numeric coefficient first (if not 1), then the factors. `pow`: `[base, exponent]`. `call`: the "
              "arguments. Atoms: `[]`.",
              "Paths for `subexpr` and `replace_at` index into `args`.",
              "`rebuild(e, e.args) == e` for every `e`.",
              "The constant of a sum comes first in `args` although printers show it last.",
              "Mathematica: `List @@ e` (Mathematica orders the terms differently).",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["(x**2 + 2*x*y + 3).args", "(3*x*y).args, (3*x*y).children"],
              "Scope": ["(x**y).args, sin(x).args, x.args"],
              "Properties and relations": ["e = x**2 + 2*x*y + 3\nrebuild(e, e.args) == e"],
          },
          related=["Expr", "subexpr", "rebuild", "terms", "replace_at"],
          guides=G),

    entry("Expr.head", [("e.head", "the `FunctionHead` of a call."),
                        ("e.name", "the name of a symbol, or the head name of a call.")],
          details=["`head` raises `TypeError` for non-calls; `name` raises `TypeError` for anything but symbols and calls.",
                   "Derivatives keep the name of the underived function and carry the orders in `head.orders`.",
                   "Mathematica: `Head[f[x]]`, `SymbolName[x]`."],
          setup=SETUP,
          examples={
              "Basic examples": ["sin(x).head, sin(x).name, x.name"],
              "Scope": ["diff(f(x), x).head.orders", "zeta(3, 5).name"],
              "Possible issues": ["# raises\n(x + 1).head"],
          },
          related=["FunctionHead", "function", "Expr.kind"],
          guides=G),

    entry("Expr.to_python", [("e.to_python()", "the value of a real rational number as a Python `int` or `Fraction`."),
                             ("int(e)", "the value of an integer as a Python `int`.")],
          details=["Raises `TypeError` for non-numbers and for non-real numbers (use `to_text` or `.args` for "
                   "Gaussian rationals).",
                   "Exact: big integers and fractions are converted without rounding.",
                   "For numerical values of non-number expressions use `evaluate`."],
          setup=SETUP,
          examples={
              "Basic examples": ["repr(rational(6, 4).to_python())", "int(number(2)**100)"],
              "Possible issues": ["# raises\n(1 + I).to_python()", "# raises\nx.to_python()"],
          },
          related=["number", "rational", "evaluate", "Expr"],
          guides=G),

    entry("canonical", [("canonical(e)", "the L0 normal form of `e`; the identity on every constructed expression.")],
          details=[
              "L0 is the cheap, terminating, idempotent normal form applied by every constructor, so "
              "`canonical(e) == e` for every `e` built through the API. It is exposed to make that contract "
              "testable and for data read from other sources.",
              "**Add**: flatten nested sums (also numeric multiples of sums: `x + 2(x + y) → 3x + 2y`), fold "
              "numbers, combine terms with equal rest, drop zeros.",
              "**Mul**: flatten, fold numbers into the coefficient, combine equal bases (`x^a x^b → x^(a+b)`, "
              "`exp(a) exp(b) → exp(a+b)`); a zero factor gives 0; no distribution.",
              "**Pow**: `x^0 → 1` (also `0^0`), `x^1 → x`, `1^a → 1`, exact integer powers of numbers, "
              "`(x^a)^n → x^(an)` for integer n (or any n when a is a rational in (−1, 1]), `(xy)^n → x^n y^n` for "
              "integer n, `(cx)^a → c^a x^a` for positive rational c. Never `(x^2)^(1/2) → x`.",
              "**Radicals**: a rational base with a rational exponent is split into an exact coefficient times prime "
              "powers with exponents in (0, 1): `sqrt(12) → 2 sqrt(3)`, `sqrt(-1) → I`. Integers above 2^128 are not factored.",
              "**Calls**: arity checks and trivial exact values (`exp(0)`, `log(1)`, `sin(0)`, `Gamma(n)` for "
              "1 ≤ n ≤ 1000, …); odd functions take the sign out and even ones drop it; `log(r) → −log(1/r)` for "
              "rational 0 < r < 1. Nothing else is evaluated: `zeta(2)` and `log(6)` stay.",
              "**Order**: factors by base then exponent; terms graded-lexicographically, highest total degree first. "
              "Printers show the constant last and lead with a positive term (`1 - x`).",
              "Anything stronger is an explicit operation: `expand`, `together`, `factor`, `simplify`.",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["canonical(x + x)", "e = (x + y)**2 * 2\ncanonical(e) == e"],
              "Scope": ["x**2 * x**3 / x", "(x**Fraction(1, 2))**4, (x**2)**Fraction(1, 2)",
                        "sqrt(Fraction(8, 9)), (-8)**rational(1, 3)",
                        "sin(-x) + cos(-x), log(Fraction(1, 3))", "zeta(2) + gamma(5)"],
              "Properties and relations": ["# The sign convention makes odd functions agree:", "atan(1 - x) + atan(x - 1)",
                                           "# expand distributes; L0 does not:", "2*(x + y), expand(2*(x + y))"],
              "Possible issues": ["# Python's ** on two plain numbers never reaches WolfSymb:",
                                  "(-8)**Fraction(1, 3)"],
          },
          algorithms=ORDER_CREDITS,
          related=["Expr", "expand", "together", "simplify", "equivalent"],
          guides=G),

    # ======================================================================= numbers and constants
    entry("number", [("number(n)", "the exact integer `n`."),
                     ("number(Fraction(p, q))", "the exact rational p/q."),
                     ("number(value, context=ctx)", "the number in the context `ctx`.")],
          details=[
              "Numbers are exact elements of Q(i), stored as pairs of reduced FLINT rationals; integers have "
              "arbitrary size.",
              "Python floats and complex numbers are never converted: they raise `ExactnessError`. Write "
              "`rational(3, 2)` or `Fraction(3, 2)` for 1.5, and use `I` for the imaginary unit.",
              "An existing `Expr` is returned unchanged. Python ints in arithmetic with expressions are converted "
              "automatically, so `number` is needed mainly to start from a number (`number(2)**100`).",
              "Mathematica: integers and `Rational[p, q]`; `Complex[a, b]` is `a + b*I`.",
          ],
          examples={
              "Basic examples": ["number(3)", "number(Fraction(6, 4))", "number(2)**100"],
              "Scope": ["number(Fraction(1, 3)) + 2*I", "1 / (1 + I)"],
              "Properties and relations": ["number(Fraction(3, 4)) == rational(3, 4)", "repr(rational(3, 4).to_python())"],
              "Possible issues": ["# raises\nnumber(1.5)", "# raises\nnumber(2 + 3j)",
                                  "# Plain Python numbers stay Python numbers until they meet an Expr:",
                                  "type(2**-1), number(2)**-1"],
          },
          algorithms=ORDER_CREDITS,
          related=["rational", "I", "Expr.to_python", "evaluate"],
          guides=G),

    entry("rational", [("rational(p, q)", "the normalised exact fraction p/q of two integers."),
                       ("rational(p)", "the integer p.")],
          details=["The result is reduced with a positive denominator. `q = 0` raises `DivisionByZeroError` "
                   "(also a `ZeroDivisionError`).",
                   "Both arguments must be integers (Python ints or integer expressions); a `Fraction` argument "
                   "raises `TypeError` (use `number(Fraction(...))`).",
                   "FacetIR: the `rat` atom `p/q` (Core and Object), `rat(p, q)` (Strict), `p/q` (Surface). "
                   "Mathematica: `Rational[p, q]`."],
          setup=SETUP,
          examples={
              "Basic examples": ["rational(6, -4)", "x**rational(1, 3)"],
              "Scope": ["to_text(rational(1, 3), 'strict'), to_text(rational(1, 3), 'fullform')"],
              "Possible issues": ["# raises\nrational(1, 0)", "# raises\nrational(Fraction(1, 2), 3)",
                                  "# In Python, 1/3 is a float; write rational(1, 3) or Fraction(1, 3):",
                                  "x**rational(1, 3) == x**Fraction(1, 3)"],
          },
          related=["number", "Expr.to_python", "sqrt"],
          guides=G),

    entry("I", [("I", "the imaginary unit i, an exact number with I**2 = −1.")],
          details=["`I` is a `number` node (the Gaussian rational 0 + 1i) in the default context; numbers are exact "
                   "elements of Q(i).",
                   "FacetIR and Mathematica both write `I`; LaTeX prints `\\mathrm{i}`. The name is protected.",
                   "To get i in another context, parse it there: `parse(\"I\", context=ctx)`.",
                   "Mathematica: `I`; SymPy: `I`."],
          setup=SETUP,
          examples={
              "Basic examples": ["I**2", "(1 + 2*I)*(3 - I)"],
              "Scope": ["1 / (1 + I)", "sqrt(-4), exp(I*pi), log(-1)", "expand((x + I)**2)"],
              "Properties and relations": ["together(1 / (x + I))", "I.kind, I.is_number()"],
              "Possible issues": ["# raises\n(1 + I).to_python()",
                                  "# raises\nsymbol('x', context=context(a='1')) * I",
                                  "parse('I', context=context(a='1')) * symbol('x', context=context(a='1'))"],
          },
          related=["number", "pi", "E", "factor", "together"],
          guides=G),

    entry("pi", [("pi", "the constant π.")],
          details=["A `constant` node of the default context. L0 knows the exact values of the built-in "
                   "functions at simple multiples of π that the rules cover (`sin(pi) = 0`, `exp(I*pi) = -1`).",
                   "Numerical values come from `evaluate(..., backend=\"arb\")` (certified balls).",
                   "FacetIR `pi`, Mathematica `Pi`, LaTeX `\\pi`, SymPy `pi`. The name is protected."],
          setup=SETUP,
          examples={
              "Basic examples": ["pi**2 / 6", "sin(pi), cos(pi), exp(I*pi)"],
              "Scope": ["evaluate(pi, backend='arb', digits=40).real", "to_mathematica(pi*x), latex(pi*x)"],
              "Properties and relations": ["zeta_reduce(zeta(2))"],
          },
          related=["E", "EulerGamma", "I", "evaluate", "zeta"],
          guides=G),

    entry("E", [("E", "Euler's number e, represented as the call `exp(1)`.")],
          details=["`E` is `exp(1)`, so the exp rules apply: `E**x → exp(x)`, `exp(x)*E → exp(x + 1)`.",
                   "It prints as `exp(1)` in FacetIR, `Exp[1]` in Mathematica and `e^{1}` in LaTeX. Reading "
                   "Mathematica's `E` gives the same node.",
                   "The FacetIR text `E` is an ordinary symbol, not this constant.",
                   "Mathematica: `E`; SymPy: `E`."],
          setup=SETUP,
          examples={
              "Basic examples": ["E", "E**x, E*exp(x)"],
              "Scope": ["diff(E**(2*x), x)", "evaluate(E, backend='arb', digits=30).real"],
              "Properties and relations": ["E == exp(1), from_mathematica('E') == E"],
              "Possible issues": ["# The surface text E is a symbol (only exp(1) is the constant):",
                                  "parse('E') == E, parse('exp(1)') == E",
                                  "# log(exp(r)) = r for real rational r:", "log(E), log(E**3)"],
          },
          related=["pi", "EulerGamma", "exp", "log"],
          guides=G),

    entry("EulerGamma", [("EulerGamma", "the Euler–Mascheroni constant γ_E = 0.5772…")],
          details=["A `constant` node; it appears in series of `Gamma` and `polygamma` and is `stieltjesGamma(0)`.",
                   "FacetIR and Mathematica `EulerGamma`, LaTeX `\\gamma_{E}`, SymPy `EulerGamma`. The name is "
                   "protected (`gamma` is free for symbols; the Gamma function is `gamma(x)`)."],
          setup=SETUP,
          examples={
              "Basic examples": ["series(gamma(1 + x), x, 0, 2)", "evaluate(EulerGamma, backend='arb', digits=30).real"],
              "Scope": ["latex(EulerGamma + 1)"],
          },
          related=["pi", "E", "Catalan", "gamma", "polygamma", "series"],
          guides=G),

    entry("Catalan", [("Catalan", "Catalan's constant G = β(2) = Σ (−1)^k/(2k + 1)² = 0.9159655941…")],
          details=["A `constant` node (like `pi` and `EulerGamma`): FacetIR and Mathematica `Catalan`, LaTeX `G`, SymPy "
                   "`Catalan`, certified values by Arb (`arb_const_catalan`). The name is protected.",
                   "Results of definite integrals (hyperlogarithms, moments of K and E, creative telescoping) and of sums "
                   "use it: ∫₀¹ atan(x)/x dx = Catalan, ∫₀¹ K(k²) dk = 2 Catalan, Σ (−1)^k/(2k + 1)² = Catalan; "
                   "simplify writes polygamma(1, 1/4) = π² + 8 Catalan and polygamma(1, 3/4) = π² − 8 Catalan."],
          setup=SETUP,
          examples={
              "Basic examples": ["evaluate(Catalan, backend='arb', digits=30).real", "latex(Catalan), to_mathematica(Catalan)"],
              "Scope": ["integrate(atan(x)/x, x, 0, 1)", "simplify(polygamma(1, Fraction(1, 4)) - pi**2)"],
              "Scripts": ["%ws\nN(Catalan, 20)\nsum[k : 0 .. inf]((-1)^k/(2 k + 1)^2)\nintegrate(atan(x)/x, x, 0, 1)"],
          },
          related=["pi", "EulerGamma", "polygamma", "integrate", "trig.exact_values", "definite.dirichletBeta",
                   "summation.closed_sum"],
          guides=G),

    entry("oo", [("oo", "positive infinity, as a limit value and as an expansion point."),
                 ("-oo", "negative infinity.")],
          details=[
              "`oo` is not an `Expr`: it is a marker returned by `limit` and accepted as the point of `series`, "
              "`asymptotic` and `limit` (the strings `\"oo\"`, `\"inf\"`, `\"Infinity\"` are accepted as points too).",
              "Arithmetic with expressions is not defined (`x + oo` raises `TypeError`); `bool(oo)` raises.",
              "`-oo` is the negative marker (`-(-oo) is oo`). Expansions at `-oo` are not supported: substitute x → −x.",
              "Prints `oo` / `-oo`, or `Infinity` / `-Infinity` under Mathematica syntax. Pickling keeps identity.",
              "Mathematica: `Infinity`; SymPy: `oo`.",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["limit(exp(x), x, oo), limit(-x, x, oo)", "series(1/(x + 1), x, oo, 3)"],
              "Scope": ["limit(1/x, x, 0, '+'), limit(1/x, x, 0, '-')",
                        "with syntax('mathematica'):\n    s = repr(oo)\ns"],
              "Possible issues": ["# raises\nx + oo", "# raises\nseries(exp(x), x, -oo, 3)"],
          },
          related=["zoo", "Indeterminate", "DirectedInfinity", "limit", "series", "asymptotic", "Unknown"],
          guides=G),

    entry("zoo", [("zoo", "complex infinity: |f| → ∞ with no known direction (a limit value).")],
          details=["Returned by `limit` when the modulus diverges but the direction cannot be determined; when the "
                   "direction is known, the result is `DirectedInfinity(z)` instead.",
                   "Not an `Expr`; `-zoo is zoo`; `bool(zoo)` raises.",
                   "Mathematica: `ComplexInfinity`; SymPy: `zoo`."],
          setup=SETUP,
          examples={
              "Basic examples": ["limit(exp(I)/x**2, x, 0)", "limit(I/x**2, x, 0)"],
              "Scope": ["with syntax('mathematica'):\n    s = repr(zoo)\ns"],
          },
          related=["oo", "Indeterminate", "DirectedInfinity", "limit"],
          guides=G),

    entry("Indeterminate", [("Indeterminate", "the limit does not exist (one-sided limits differ, or an oscillation persists).")],
          details=["A limit value distinct from `Unknown`: `Indeterminate` is a proved non-existence, `Unknown` "
                   "means the kernel could not decide.",
                   "Not an `Expr`; `bool(Indeterminate)` raises. Mathematica: `Indeterminate`."],
          setup=SETUP,
          examples={
              "Basic examples": ["limit(1/x, x, 0)", "limit(sin(1/x), x, 0)"],
              "Properties and relations": ["limit(x*sin(x), x, oo)"],
          },
          related=["oo", "zoo", "Unknown", "limit"],
          guides=G),

    # ======================================================================= contexts
    entry("Context", [("Context", "the class of contexts: immutable settings that every expression belongs to.")],
          details=[
              "Attributes: `id` (a stable string `ctx:…` derived from the settings), `characteristic` (0 or a word-size prime p, see `context`), "
              "`conventions` (a dict of strings) and `live_nodes` (the number of interned nodes currently alive).",
              "Every expression belongs to exactly one context (`e.context`). Expressions from different contexts "
              "are never equal, and combining them raises `ContextMismatchError`.",
              "Contexts are created by `context(...)`, which returns the same object for the same settings; they "
              "live for the whole process. Equality is identity.",
              "Each context has its own intern table, symbols and function declarations.",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["c = context(metric='mostly-minus')\nc.id, c.conventions",
                                 "x.context == default_context()"],
              "Scope": ["xc = symbol('x', context=c)\nxc == x, xc.context is c"],
              "Possible issues": ["# raises\nxc + x",
                                  "# Python numbers adapt to the context; the default-context constants do not:",
                                  "xc + 1", "# raises\nxc * pi"],
          },
          algorithms=INTERN_CREDITS,
          related=["context", "default_context", "symbol", "function", "deserialize", "errors"],
          guides=G),

    entry("context", [("context(**conventions)", "the immutable context with these conventions (characteristic 0)."),
                      ("context(characteristic=p, **conventions)", "a context whose polynomial operations work over F_p."),
                      ("context()", "the default context.")],
          details=[
              "Idempotent: the same settings return the same `Context` object, so contexts can be created freely.",
              "Convention values are stored as strings (`context(n=3)` stores `\"3\"`). The kernel itself reads no "
              "convention in v0.1; they label expressions (and their digests and serialisations) for code built on top.",
              "`characteristic=p` (a word-size prime) makes the polynomial layer work over F_p for expressions of "
              "this context: `expand`, `together`, `cancel`, `factor`, `gcd_poly` and `solve_linear` reduce modulo p "
              "(an explicit `modulus=` argument takes precedence). Expression constructors still do exact arithmetic "
              "over Q(i), so `2 + 5` is `7`, not `0` (as with Mathematica's `Modulus -> p` option). Other values "
              "raise `UnsupportedDomainError`.",
              "Pass the context to `symbol`, `symbols`, `function`, `number`, `rational`, `parse` and `deserialize`.",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["c = context(metric='mostly-minus')\nc", "context(metric='mostly-minus') is c"],
              "Scope": ["context() is default_context()", "context(loops=2).conventions",
                        "u = parse('u^2 + I', context=c)\nu.context is c"],
              "Properties and relations": ["# Contexts enter digests: the same text gives different digests",
                                           "digest(parse('x', context=c)) == digest(x)"],
              "Options": ["c7 = context(characteristic=7)\nt = symbol('t', context=c7)\nexpand((t + 1)**7), factor(t**7 - t)",
                          "# Constructors stay exact over Q(i):", "t*7 + 2 + 5"],
              "Possible issues": ["# raises\ncontext(characteristic=4)"],
          },
          related=["Context", "default_context", "symbol", "parse", "digest"],
          guides=G),

    entry("default_context", [("default_context()", "the context used when no context is given.")],
          details=["It has characteristic 0 and no conventions; `context()` returns the same object.",
                   "The module constants `I`, `pi`, `E` and `EulerGamma` live in it."],
          setup=SETUP,
          examples={
              "Basic examples": ["default_context()", "pi.context is default_context(), x.context is default_context()"],
          },
          related=["context", "Context"],
          guides=G),

    # ======================================================================= text and serialisation
    entry("parse", [("parse(text)", "the expression written in `text` (FacetIR Surface by default)."),
                    ("parse(text, dialect)", "reads the dialect \"surface\", \"strict\", \"core\", \"object\" or \"mathematica\"."),
                    ("parse(text, symbols={name: expr})", "resolves the names in `symbols` first.")],
          details=[
              "Dialects: the FacetIR projections Surface (`x^2 + sin(x)`), Strict (`+(x, 1)`, `rat(1, 3)`), Core "
              "(S-expressions `(+ x 1)`) and Object (JSON), and `\"mathematica\"` (InputForm or FullForm, see "
              "`from_mathematica`). Without a dialect the current syntax decides (`set_syntax`).",
              "Reading applies L0 only and never evaluates code. The one exception is `diff[x](...)` (Mathematica "
              "`D[...]`), which is evaluated.",
              "Unknown function names are declared in the target context with the arity used; `strict=True` makes "
              "them errors instead. `context=` chooses the context of the result.",
              "Operation heads (`expand(...)`, `simplify(...)`), binders, sets, rules and `@`-attributes raise "
              "`UnsupportedInterchangeError`; use `run` for operations.",
              "Real literals (`1.5`) raise `ExactnessError`; malformed text raises `ParseError` with the offset.",
              "Prefix minus binds below `^` (`-x^2` is `-(x^2)`); juxtaposition multiplies (`2 x`, `a b`, "
              "`(a + b)(c - d)`; `f (x)` with a space is a product); `e /. x -> v` substitutes, `e // f` applies f; "
              "`u'(x)` and `diff[x : 2](f)` differentiate (FacetIR amendment of 24 October 2026).",
              "Mathematica: `ToExpression[text, InputForm]` without evaluation.",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["parse('x^2 + sin(x)/3')", "parse('x^2 + sin(x)') == x**2 + sin(x)",
                                 "parse('2 x^2 - 3x + 1 /. x -> 2')", "parse(\"u''(x) + u(x)\")"],
              "Scope": ["parse('+(*(2, x), rat(1, 3))', 'strict')", "parse('(+ (^ x 2) (* -1/3 y))', 'core')",
                        "parse('{\"head\":\"sin\",\"args\":[{\"atom\":\"sym\",\"value\":\"x\"}]}', 'object')",
                        "parse('x^2 + Sin[x]', 'mathematica')",
                        "parse('diff[x](x^3 + f(x))')"],
              "Options": ["parse('a*b', symbols={'a': x + 1})", "p = parse('psi(x, y)')\np.head",
                          "# raises\nparse('undeclared(x)', strict=True)",
                          "parse('u + 1', context=context(metric='mostly-minus')).context.conventions"],
              "Properties and relations": ["# Every projection round-trips:",
                                           "e = (x + 1)**2/(y - 2) - I*x/3\nall(parse(to_text(e, p), p) == e for p in ('surface', 'strict', 'core', 'object'))"],
              "Possible issues": ["# Unary minus binds tighter than ^ in FacetIR:", "parse('-x^2')",
                                  "# raises\nparse('2 x')", "# raises\nparse('1.5*x')",
                                  "# raises\nparse('expand((x + 1)^2)')", "# raises\nparse('a_k')"],
          },
          algorithms=FACET_CREDITS + MMA_CREDITS,
          related=["to_text", "from_mathematica", "set_syntax", "run", "deserialize", "function"],
          guides=G),

    entry("to_text", [("to_text(e)", "`e` in the FacetIR Surface projection."),
                      ("to_text(e, projection)", "`e` in \"surface\", \"strict\", \"core\", \"object\", \"latex\", \"mathematica\" or \"fullform\".")],
          details=[
              "Surface is the readable infix form (with `-`, `/` and `sqrt`); Strict writes every operator as a "
              "call; Core is an S-expression; Object is JSON with `head`/`args` and typed atoms (`int`, `rat`, `sym`).",
              "`\"latex\"` is the same as `latex(e)`; `\"mathematica\"` and `\"fullform\"` as `to_mathematica(e)` and "
              "`to_mathematica(e, full_form=True)`.",
              "The four FacetIR projections are read back exactly by `parse(text, projection)`.",
              "`to_text` does not depend on `set_syntax`; `str(e)` and `repr(e)` do.",
              "An unknown projection raises `UnsupportedInterchangeError`.",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["e = (x + 1)**2/(y - 2) - I*x/3\nto_text(e)", "to_text(e, 'core')"],
              "Scope": ["to_text(e, 'strict')", "to_text(x/3 + 1, 'object')", "to_text(e, 'mathematica')",
                        "to_text(e, 'fullform')", "to_text(diff(f(x), x)), to_text(diff(f(x**2), x))"],
              "Possible issues": ["# raises\nto_text(e, 'json')"],
          },
          algorithms=FACET_CREDITS,
          related=["parse", "latex", "to_mathematica", "set_syntax", "serialize"],
          guides=G),

    entry("to_mathematica", [("to_mathematica(e)", "`e` in Mathematica InputForm."),
                             ("to_mathematica(e, full_form=True)", "`e` in Mathematica FullForm.")],
          details=[
              "Built-in heads map to their Mathematica names (`Sin`, `Gamma`, `PolyGamma`, `Zeta`, …); multiple "
              "zeta values print as `MZV[s1, ..., sk]`, harmonic polylogarithms as `HPL[{m...}, x]`, Goncharov "
              "polylogarithms as `G[{a...}, y]`, the noncommutative product as `a**b`.",
              "Derivatives print as `Derivative[n...][f][args]`; `E` prints as `Exp[1]`; Greek names print as named "
              "characters (`alpha` → `\\[Alpha]`).",
              "FullForm writes `Rational[p, q]` and `Complex[a, b]` explicitly; the order of arguments follows "
              "Mathematica's (constants first).",
              "The output reads back with `from_mathematica` (and in Mathematica with `ToExpression`).",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["e = (x + 1)**2/(y - 2) + pi*sin(x) - I*x/3\nto_mathematica(e)",
                                 "to_mathematica(e, full_form=True)"],
              "Scope": ["to_mathematica(diff(f(x), x)), to_mathematica(zeta(3, 5)), to_mathematica(gamma(x))",
                        "to_mathematica(symbol('alpha')**2 + E)"],
              "Properties and relations": ["from_mathematica(to_mathematica(e)) == e"],
              "Possible issues": ["# Symbol names are not escaped: a symbol E (or N, Pi, ...) means the built-in in Mathematica:",
                                  "to_mathematica(symbol('E')), from_mathematica(to_mathematica(symbol('E')))"],
          },
          algorithms=MMA_CREDITS,
          related=["from_mathematica", "to_text", "set_syntax", "syntax", "latex"],
          guides=G),

    entry("from_mathematica", [("from_mathematica(text)", "the expression written in Mathematica syntax (InputForm or FullForm)."),
                               ("from_mathematica(text, symbols=..., context=..., strict=False)", "as `parse(text, \"mathematica\", ...)`.")],
          details=[
              "Accepts InputForm with implicit multiplication (`2 x y`), FullForm (`Plus[x, Times[2, y]]`), "
              "`Rational[p, q]`, `Complex[a, b]`, `E`, `Pi`, `I`, `EulerGamma`, primes `f'[x]`, `Derivative[...]`, "
              "and Greek named characters (`\\[Alpha]` ↔ `alpha`).",
              "`D[e, x]`, `D[e, {x, n}]` and `D[e, x, y]` are evaluated (a derivative has no unevaluated form). "
              "Other operation heads (`Expand[...]`, `Simplify[...]`) raise `UnsupportedInterchangeError`; use "
              "`run(text, \"mathematica\")` to execute operations.",
              "Real literals raise `ExactnessError`; unknown heads are declared as user functions unless `strict=True`.",
              "Only L0 is applied: the result is the WolfSymb normal form of the input, not Mathematica's evaluation.",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["from_mathematica('x^2 + Sin[x] + 2 x y')", "from_mathematica('Plus[x, Times[Rational[1, 3], y]]')"],
              "Scope": ["from_mathematica(\"f'[x] + Derivative[2][f][x]\")", "from_mathematica('D[Sin[x]^2, {x, 2}]')",
                        "from_mathematica('\\\\[Alpha] + E^x + Pi + MZV[3, 5]')"],
              "Possible issues": ["# raises\nfrom_mathematica('Expand[(x + 1)^2]')", "# raises\nfrom_mathematica('0.5 x')",
                                  "run('Expand[(x + 1)^2]', 'mathematica')"],
          },
          algorithms=MMA_CREDITS,
          related=["to_mathematica", "parse", "run", "set_syntax"],
          guides=G),

    entry("latex", [("latex(e)", "LaTeX source for `e` (output only).")],
          details=["The same as `to_text(e, \"latex\")`. Built-ins use `\\sin`, `\\Gamma`, `\\zeta`, …; i prints as "
                   "`\\mathrm{i}`, γ_E as `\\gamma_{E}`, Greek symbol names as Greek letters, other multi-letter "
                   "names in `\\mathrm`.",
                   "Derivatives of user functions print with `\\partial`.",
                   "In Jupyter, expressions render through `_repr_latex_`, which wraps this in `$...$`.",
                   "There is no LaTeX reader. Mathematica: `TeXForm[e]`."],
          setup=SETUP,
          examples={
              "Basic examples": ["latex((x + 1)**2/(y - 2) - I*x/3)", "latex(sqrt(x)/2 + x**Fraction(1, 3))"],
              "Scope": ["latex(symbol('alpha')*symbol('beta2') + gamma(x) + EulerGamma)", "latex(diff(f(x), x))"],
              "Possible issues": ["# E is exp(1) and prints with an explicit exponent:", "latex(E)"],
          },
          related=["to_text", "to_mathematica", "Expr"],
          guides=G),

    entry("set_syntax", [("set_syntax(\"facet\")", "print expressions in FacetIR Surface (the default) and parse Surface by default."),
                         ("set_syntax(\"mathematica\")", "print in Mathematica InputForm and parse Mathematica by default.")],
          details=["Affects `repr`/`str` of expressions, series and limit values, and the default dialect of `parse` "
                   "and `run`. It is presentation only and never changes what an expression is.",
                   "The setting is global to the process; use the context manager `syntax(...)` for a temporary switch.",
                   "Other names raise `ValueError`."],
          setup=SETUP,
          examples={
              "Basic examples": ["set_syntax('mathematica')\ns = repr(sin(x)**2 + pi)\nset_syntax('facet')\ns",
                                 "get_syntax()"],
              "Possible issues": ["# raises\nset_syntax('latex')"],
          },
          related=["get_syntax", "syntax", "to_text", "parse", "to_mathematica"],
          guides=G),

    entry("get_syntax", [("get_syntax()", "the current display syntax, \"facet\" or \"mathematica\".")],
          details=["The value set by `set_syntax`, or inside a `with syntax(...)` block the block's syntax. The default "
                   "is \"facet\" (FacetIR Surface).",
                   "It decides how `str`/`repr` print expressions and which dialect `parse` and `run` read when no "
                   "dialect is given; `to_text(e)` and `to_mathematica(e)` are independent of it."],
          setup=SETUP,
          examples={"Basic examples": ["get_syntax()", "with syntax('mathematica'):\n    inner = get_syntax()\ninner, get_syntax()"]},
          related=["set_syntax", "syntax"],
          guides=G),

    entry("syntax", [("with syntax(name): ...", "switches the display and parse syntax inside the block and restores it afterwards.")],
          details=["`name` is \"facet\" or \"mathematica\", as for `set_syntax`. The previous syntax is restored even "
                   "when the block raises."],
          setup=SETUP,
          examples={
              "Basic examples": ["with syntax('mathematica'):\n    s = str((x + 1)**2 / y + gamma(x))\ns",
                                 "with syntax('mathematica'):\n    e = parse('Sin[x]^2')\ne"],
          },
          related=["set_syntax", "get_syntax", "to_mathematica"],
          guides=G),

    entry("serialize", [("serialize(e)", "deterministic bytes (CBOR, schema version 1) encoding `e` and its context.")],
          details=[
              "The output is a CBOR map with `format` (\"wolfsymb\"), `schema` (1), `context` (characteristic and "
              "conventions), `nodes` (every distinct node once, in post-order, children referenced by index) and "
              "`root`. Shared subexpressions are stored once, so the size follows the DAG, not the tree.",
              "Byte-identical across processes, hash seeds, thread counts and machines: the encoding depends only "
              "on the canonical structure. Symbols keep their assumptions, calls their heads and derivative orders.",
              "Only `format=\"cbor\"`, `schema_version=1` are supported (others raise `UnsupportedDomainError`).",
              "`pickle` and `copy` use this encoding, so expressions can be sent to other processes directly.",
              "Mathematica: `BinarySerialize` (a different format).",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["e = (x + 1)**2/(y - 2) + sin(x)\nb = serialize(e)\nlen(b), b[:16]", "deserialize(b) == e"],
              "Scope": ["# Sharing is preserved: 30 powers of one sum stay small",
                        "len(serialize(add((x + 1)**k for k in range(30))))",
                        "deserialize(serialize(symbol('p', positive=True))).assumptions"],
              "Properties and relations": ["serialize(e) == serialize(deserialize(serialize(e)))",
                                           "# digest is SHA-256 over these bytes:", "len(digest(e))"],
              "Possible issues": ["# raises\nserialize(e, format='json')"],
          },
          algorithms=CBOR_CREDITS + INTERN_CREDITS,
          related=["deserialize", "digest", "to_text", "Context"],
          guides=G),

    entry("deserialize", [("deserialize(data)", "the expression encoded by `serialize`, in its original context."),
                          ("deserialize(data, context=ctx)", "rebuilds it in the context `ctx`."),
                          ("deserialize(data, max_bytes=n)", "refuses inputs longer than n bytes (default 256 MiB).")],
          details=[
              "A validating decoder that never executes code: every field is checked (canonical rationals, UTF-8 "
              "text, backward node references only, known node kinds, schema version), and the expression is "
              "rebuilt through the L0 constructors.",
              "Malformed, truncated or oversized input raises `DeserializationError`.",
              "Without `context`, the context is recreated from the stored settings (the same object as "
              "`context(**conventions)`).",
              "The `validate` argument is accepted for compatibility; validation is always on.",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["b = serialize(x**2 + f(x) + diff(f(x), x))\ndeserialize(b)"],
              "Options": ["c = context(metric='mostly-minus')\ndeserialize(b, context=c).context is c",
                          "# raises\ndeserialize(b, max_bytes=10)"],
              "Possible issues": ["# raises\ndeserialize(b[:-3])", "# raises\ndeserialize(b'not cbor')"],
          },
          algorithms=CBOR_CREDITS,
          related=["serialize", "digest", "context", "errors"],
          guides=G),

    entry("digest", [("digest(e)", "a stable SHA-256 hex digest of the L0 form of `e`.")],
          details=["Computed as SHA-256 of the tag `wolfsymb-digest-v1` followed by `serialize(e)`, so it covers the "
                   "structure, exact numbers, symbol names and assumptions, function heads and the context settings.",
                   "The same on every platform, process and thread count: suitable as a cache key or for "
                   "deduplication across machines (Python's `hash(e)` is also deterministic, but only 64 bits).",
                   "Equal digests mean L0-equal expressions (up to SHA-256 collisions), not merely equivalent ones.",
                   "Mathematica: `Hash[e, \"SHA256\"]` (different input encoding)."],
          setup=SETUP,
          examples={
              "Basic examples": ["digest(x + 1)", "digest(x + 1) == digest(1 + x)"],
              "Scope": ["digest(symbol('x', real=True)) == digest(x)",
                        "digest(symbol('x', context=context(m='1'))) == digest(x)"],
              "Properties and relations": ["# Equivalent but not L0-equal expressions have different digests:",
                                           "digest((x + 1)**2) == digest(x**2 + 2*x + 1)"],
          },
          algorithms="- SHA-256: NIST FIPS 180-4, *Secure Hash Standard* (2015), [doi:10.6028/NIST.FIPS.180-4](https://doi.org/10.6028/NIST.FIPS.180-4).\n" + CBOR_CREDITS,
          related=["serialize", "Expr", "stats", "capabilities"],
          guides=G),

    # ======================================================================= structure
    entry("free_symbols", [("free_symbols(e)", "the set of symbols occurring in `e`.")],
          details=["Constants (`pi`, `EulerGamma`, `I`) are not symbols. Symbols inside function arguments and "
                   "derivatives are included; there are no bound variables in v0.1.",
                   "Symbols with the same name but different assumptions are different elements.",
                   "Mathematica: `Variables[e]` (which returns non-polynomial atoms too); SymPy: `e.free_symbols`."],
          setup=SETUP,
          examples={
              "Basic examples": ["sorted(free_symbols(x*y + sin(z) + pi), key=str)"],
              "Scope": ["free_symbols(diff(f(x), x)), free_symbols(number(3))",
                        "len(free_symbols(x + symbol('x', real=True)))"],
          },
          related=["symbol", "substitute", "describe", "stats"],
          guides=G),

    entry("terms", [("terms(e)", "the first 50 top-level terms of a sum, in canonical order."),
                    ("terms(e, offset, limit)", "the terms with indices offset … offset + limit − 1.")],
          details=["For a non-sum, `[e]` (sliced the same way). The terms are those of `e.args`: the numeric "
                   "constant first (if nonzero), then each term with its coefficient.",
                   "Use it to page through very large sums without printing them; `term_count` gives the total in O(1).",
                   "Mathematica: `Take[List @@ e, {offset + 1, offset + limit}]`."],
          setup=SETUP,
          examples={
              "Basic examples": ["terms(x**3 + 2*x**2 + x + 1)", "e = expand((x + y + 1)**8)\nterms(e, offset=10, limit=3)"],
              "Scope": ["terms(sin(x)), terms(x + 1, offset=5)"],
          },
          related=["term_count", "Expr.args", "describe", "add"],
          guides=G),

    entry("term_count", [("term_count(e)", "the number of top-level terms of a sum (1 for anything else), in O(1).")],
          details=["The numeric constant of a sum counts as a term. Mathematica: `Length[e]` for a `Plus`."],
          setup=SETUP,
          examples={
              "Basic examples": ["term_count(expand((x + y + 1)**10))", "term_count(x*y), term_count(x + 1)"],
          },
          related=["terms", "leaf_count", "stats", "describe"],
          guides=G),

    entry("leaf_count", [("leaf_count(e)", "Mathematica's LeafCount of `e`.")],
          details=["Counts atoms and heads of the Mathematica FullForm: `Rational[p, q]` and `Complex[a, b]` are "
                   "decomposed, `exp(x)` counts as `Power[E, x]`. It agrees with Mathematica's `LeafCount`, which "
                   "makes it a comparable size measure (it is the default measure of `simplify`)."],
          setup=SETUP,
          examples={
              "Basic examples": ["leaf_count(x**2 + sin(x))", "leaf_count(rational(1, 2)), leaf_count(1 + I), leaf_count(exp(x))"],
              "Properties and relations": ["to_mathematica(x**2 + sin(x), full_form=True)"],
          },
          related=["stats", "describe", "simplify", "measure", "term_count"],
          guides=G),

    entry("describe", [("describe(e)", "a compact summary of `e` as a dict, instead of the full expression.")],
          details=["Keys: `kind`, `terms` (top-level term count), `free_symbols` (names), `functions` (head names), "
                   "`unique_nodes` (DAG size), `tree_size` (size with sharing expanded, a float since it can be "
                   "astronomically large), `depth`, `rational_in_symbols`, `context` (its id) and `preview` (the "
                   "Surface text, cut at 200 characters).",
                   "Use it to inspect large results without printing them; `stats` gives numeric statistics only."],
          setup=SETUP,
          examples={
              "Basic examples": ["describe((x + 1)**3 + sin(y))"],
              "Applications": ["# A DAG with heavy sharing: small unique_nodes, large tree_size",
                               "e = x\nfor k in range(10):\n    e = sin(e) + cos(e)\nd = describe(e)\nd['unique_nodes'], d['tree_size'], d['depth'], len(d['preview'])"],
              "Possible issues": ["# The preview is cut at 200 characters, but it is cut from the full Surface text, so describe "
                                  "costs time proportional to the tree size. For expressions with heavy sharing (tree_size far "
                                  "above unique_nodes) use stats, which never renders text."],
          },
          related=["stats", "terms", "term_count", "leaf_count", "free_symbols"],
          guides=G),

    entry("stats", [("stats(e)", "structural statistics of `e` from one traversal, without rendering it.")],
          details=["Keys: `unique_nodes`, `tree_size`, `depth`, `term_count`, `leaf_count`, `rational_in_symbols`, "
                   "`polynomial`, `gaussian` (a non-real number occurs), `max_coefficient_bits`, `symbols` (count) and "
                   "`calls` (count of distinct calls).",
                   "Designed as features for search and learning tools (see `simplify`), and as a cheap size check."],
          setup=SETUP,
          examples={
              "Basic examples": ["stats(expand((x + y + 1)**4))", "stats(sin(x)/(1 + I*x))['gaussian']"],
              "Applications": ["# Sizes of a DAG whose tree would never fit in memory:",
                               "e = x\nfor k in range(40):\n    e = sin(e) + cos(e)\ns = stats(e)\ns['unique_nodes'], s['tree_size'], s['leaf_count']"],
          },
          related=["describe", "leaf_count", "poly_info", "digest"],
          guides=G),

    entry("subexpr", [("subexpr(e, path)", "the subexpression of `e` at `path`, a sequence of indices into `Expr.args`.")],
          details=["`subexpr(e, [])` is `e`; `subexpr(e, [i, j])` is `e.args[i].args[j]`. Indices follow the canonical "
                   "order of `args` (the numeric coefficient or constant first). An index out of range raises "
                   "`UnsupportedDomainError`.",
                   "Paths are those used by `replace_at` and by the actions of `simplify`.",
                   "Mathematica: `Part[e, i, j]` (`e[[i, j]]`), with 1-based indices and Mathematica's own order."],
          setup=SETUP,
          examples={
              "Basic examples": ["e = sin(x) + 3*cos(y)\ne.args", "subexpr(e, [0, 1]), subexpr(e, [0, 1, 0])"],
              "Possible issues": ["# raises\nsubexpr(e, [5])"],
          },
          related=["replace_at", "Expr.args", "rebuild", "replace"],
          guides=G),

    # ======================================================================= substitution
    entry("substitute", [("substitute(e, {s1: v1, s2: v2, ...})", "replaces the symbols s1, s2, … by v1, v2, … simultaneously.")],
          details=[
              "Keys must be symbols; values are expressions or exact Python numbers. All replacements happen at "
              "once (`{x: y, y: x}` swaps), and the result is rebuilt through L0, so exact values propagate "
              "(`sin(pi) → 0`, `exp(0) → 1`).",
              "Substituting a value that makes a denominator zero raises `DivisionByZeroError`.",
              "Derivatives of user functions evaluated at a point become `fderiv(f, seq{...}, point)`.",
              "A non-symbol key raises `UnsupportedDomainError` (use `replace` for subtrees); `simultaneous=False` is "
              "not supported. String keys are not accepted.",
              "Mathematica: `e /. {x -> v1, y -> v2}` restricted to symbols; SymPy: `e.subs({...}, simultaneous=True)`.",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["substitute(x**2 + y, {x: 2})", "substitute(x**2 + y, {x: y, y: x})"],
              "Scope": ["substitute(sin(x) + exp(x*y), {x: pi, y: 0})", "substitute(diff(f(x), x), {x: 0})",
                        "substitute(x/(x + y), {y: Fraction(1, 2)})"],
              "Applications": ["# Exact evaluation at a rational point:", "substitute((x**3 - 1)/(x - 1), {x: Fraction(2, 3)})"],
              "Properties and relations": ["# replace works on any subtree; substitute only on symbols:",
                                           "replace(x*y + sin(x*y), x*y, z)"],
              "Possible issues": ["# raises\nsubstitute(1/x, {x: 0})", "# raises\nsubstitute(x*y, {x*y: z})",
                                  "# raises\nsubstitute(x + y, {'x': 1})"],
          },
          related=["replace", "replace_at", "free_symbols", "evaluate", "evaluate_mod"],
          guides=G),

    entry("replace", [("replace(e, old, new)", "replaces every occurrence of the subtree `old` in `e` by `new`.")],
          details=["Structural replacement without patterns: a node is replaced exactly when it is L0-equal to `old`. "
                   "The result is rebuilt through L0.",
                   "Only whole nodes match: `x*y` is not found inside `x*y*z` (a single product node), and `x + y` is "
                   "not found inside `x + y + z`.",
                   "Mathematica: `e /. old -> new` without pattern variables."],
          setup=SETUP,
          examples={
              "Basic examples": ["replace(x*y + sin(x*y), x*y, z)", "replace(f(x) + f(y), f(x), 0)"],
              "Scope": ["replace(sin(x) + sin(x)**2, sin(x), y)", "replace(2*x*y + 3, x*y, z)"],
              "Possible issues": ["# Sub-products and sub-sums are not subtrees:", "replace(x*y*z, x*y, 1), replace(x + y + z, x + y, 1)",
                                  "# L0 may have merged the target first: exp(x)*exp(y) is exp(x + y)",
                                  "replace(exp(x)*exp(y), exp(x), 2)"],
          },
          related=["substitute", "replace_at", "subexpr", "rebuild"],
          guides=G),

    entry("replace_at", [("replace_at(e, path, value)", "replaces only the subexpression at `path` by `value`.")],
          details=["`path` is a sequence of indices into `Expr.args` (see `subexpr`); `replace_at(e, [], v)` is `v`. "
                   "The spine above the path is rebuilt through L0, so the result is canonical (terms may merge).",
                   "Unlike `replace`, other occurrences of the same subtree are untouched.",
                   "Mathematica: `ReplacePart[e, {i, j} -> value]`."],
          setup=SETUP,
          examples={
              "Basic examples": ["e = sin(x) + sin(y)\nreplace_at(e, [0, 0], z)"],
              "Scope": ["(x*y + x).args", "replace_at(x*y + x, [0, 1], 2)"],
              "Properties and relations": ["replace(sin(x)*f(sin(x)), sin(x), y), replace_at(sin(x)*f(sin(x)), [1], y)"],
          },
          related=["subexpr", "replace", "rebuild", "Expr.args"],
          guides=G),

    entry("rebuild", [("rebuild(like, args)", "a node of the same kind (and head) as `like` built from a new argument list.")],
          details=["Rebuilds through L0: `rebuild(x + y, [x, x])` is `2*x`. `rebuild(e, e.args) == e` for every non-atom.",
                   "Atoms have no arguments: `rebuild` on a symbol or number raises `ArityError`.",
                   "Mathematica: `Apply[Head[like], args]`."],
          setup=SETUP,
          examples={
              "Basic examples": ["rebuild(x + y, [x, x]), rebuild(sin(x), [y]), rebuild(x**2, [y, 3])"],
              "Applications": ["# A bottom-up map, here applying expand to every argument:",
                               "def bottom_up(e, fn):\n    if not e.args:\n        return e\n    return fn(rebuild(e, [bottom_up(a, fn) for a in e.args]))\n"
                               "bottom_up(sin((x + 1)**2) + f((y - 1)**2), lambda t: expand(t) if t.kind == 'pow' else t)"],
              "Possible issues": ["# raises\nrebuild(x, [y])"],
          },
          related=["Expr.args", "replace_at", "subexpr"],
          guides=G),

    # ======================================================================= equivalence
    entry("equivalent", [("equivalent(a, b)", "`True` if a = b is proved, `False` if refuted with a witness, `Unknown` otherwise."),
                         ("equivalent(a, b, evidence=True)", "a dict with `value`, `trust`, `witness` and `method`.")],
          details=[
              "The ladder: (1) L0 equality; (2) the canonical rational form of a − b over Q(i), when a − b is "
              "rational in its symbols; (3) the canonical rational form with non-rational atoms (calls, radicals, "
              "symbolic powers) treated as independent indeterminates; (4) for sin, cos, tan, sinh, cosh, tanh and exp "
              "of Q(i)-linear arguments, the exponential form: each monomial m of the arguments gets variables "
              "exp(m/L) and exp(i m/L), and a − b becomes a rational function of them (`trig_identity`). A zero form "
              "proves equality.",
              "`False` is returned only with a witness: an integer point where both sides are defined and either "
              "become different exact numbers or have a difference whose ball (arb) excludes zero, which is a proof "
              "(`witness` maps symbol names to integers; points come from a deterministic pseudo-random sequence).",
              "Otherwise the answer is `Unknown` — never a guess: identities between other atoms (Γ(x + 1) = x Γ(x)) give "
              "`Unknown`, never a wrong `False`.",
              "With `evidence=True` the answer is a dict {value, trust, witness, method}: `trust` is `\"certified\"` "
              "for every decision (`True` by exact computation, `False` from a witness point checked in the symbols' "
              "assumption domain or a ball that excludes zero; a separate trusted checker does not exist yet) and "
              "`None` for `Unknown`; `method` names the step of the ladder that decided.",
              "`budget=Budget(seconds=s)` bounds the time (raises `TimeBudgetExceeded`). Numerical evaluation never "
              "decides `True`; it decides `False` only through a ball that excludes zero.",
              "Mathematica: `PossibleZeroQ[a - b]` or `Simplify[a == b]`, but with three explicit outcomes.",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["equivalent((x + 1)**2, x**2 + 2*x + 1)", "equivalent((x + 1)**2, x**2 + 1)",
                                 "equivalent(x + 1, x + 2), equivalent(sin(x) + 1, sin(x))",
                                 "equivalent(sin(x)**2 + cos(x)**2, 1)",
                                 "%ws\nequivalent(sqrt(8), 2*sqrt(2))"],
              "Options": ["equivalent((x + 1)**2, x**2 + 1, evidence=True)",
                          "equivalent(1/(x - 1) - 1/(x + 1), 2/(x**2 - 1), evidence=True)['method']"],
              "Scope": ["equivalent(sin(x)*(x + 1), x*sin(x) + sin(x))", "equivalent(exp(2*x), exp(x)**2)",
                        "equivalent((x + y)**30, expand((x + y)**30))"],
              "Applications": ["# Test with `is`, because Unknown has no truth value:",
                               "r = equivalent(gamma(x + 1), x*gamma(x))\n'proved' if r is True else 'refuted' if r is False else 'undecided'",
                               "# Trigonometric identities are decided through exponential forms:",
                               "equivalent(cos(3*x), 4*cos(x)**3 - 3*cos(x)), equivalent(tan(2*x), 2*tan(x)/(1 - tan(x)**2))"],
              "Properties and relations": ["# == is structural only:", "(x + 1)**2 == x**2 + 2*x + 1"],
              "Possible issues": ["# raises\nbool(equivalent(gamma(x + 1), x*gamma(x)))",
                                  "# Principal branches matter: sqrt(x^2) is not x (refuted at a negative point):",
                                  "equivalent(sqrt(x**2), x, evidence=True)"],
          },
          algorithms="""
- Canonical rational form over Q(i) (see `together`): multivariate polynomial arithmetic and gcds in
  [FLINT](https://flintlib.org) (`fmpz_mpoly`).
- Refutation by exact evaluation at random points is the Schwartz–Zippel idea (J. T. Schwartz, *Fast
  probabilistic algorithms for verification of polynomial identities*, J. ACM 27 (1980),
  [doi:10.1145/322217.322225](https://doi.org/10.1145/322217.322225); R. Zippel, EUROSAM 1979), used
  here only in the safe direction: a point where the sides differ is a proof of `False`.
""",
          related=["Unknown", "Expr", "together", "canonical", "simplify", "budget"],
          guides=G),

    entry("Unknown", [("Unknown", "the third truth value: the kernel could not decide.")],
          details=["Returned by `equivalent` and `limit` (and other tri-state predicates) when neither answer is proved.",
                   "`bool(Unknown)` raises `TypeError`, so `if equivalent(a, b):` cannot silently treat it as true "
                   "or false. Test with `r is True`, `r is False`, `r is Unknown`.",
                   "A singleton (pickling keeps identity); prints `Unknown`."],
          setup=SETUP,
          examples={
              "Basic examples": ["equivalent(gamma(x + 1), x*gamma(x))", "equivalent(gamma(x + 1), x*gamma(x)) is Unknown"],
              "Scope": ["limit(x*sin(x), x, oo)"],
              "Possible issues": ["# raises\nif Unknown:\n    pass"],
          },
          related=["equivalent", "limit", "Indeterminate"],
          guides=G),

    # ======================================================================= budgets
    entry("budget", [("budget(terms=None, seconds=None, nodes=None)", "an immutable `Budget` (None means unlimited).")],
          details=["A convenience constructor for `Budget(...)`.",
                   "`terms` limits the output size of `expand` (it estimates the size first and raises "
                   "`ExpansionBudgetExceeded` before allocating); `seconds` runs the operation under `time_limit`. "
                   "`nodes` bounds the size of the result: more distinct DAG nodes raise `NodeBudgetExceeded`, whose `.partial` is that result.",
                   "Accepted by `expand`, `together`, `cancel`, `factor`, `gcd_poly`, `numerator`, `denominator`, "
                   "`factor_terms`, `collect`, `apart`, `apply_op` and `equivalent`."],
          setup=SETUP,
          examples={
              "Basic examples": ["budget(terms=100)", "# raises\nexpand((x + y + z)**20, budget=budget(terms=100))"],
              "Scope": ["expand((x + y)**3, budget=budget(terms=100, seconds=1.0))"],
          },
          related=BUDGET_REL[:1] + ["Budget", "expand", "errors"],
          guides=G),

    entry("Budget", [("Budget(terms=None, seconds=None, nodes=None)", "an immutable resource budget for one operation.")],
          details=["A frozen dataclass with fields `terms`, `seconds` and `nodes` (`None` = unlimited). See `budget` "
                   "for which operations read which field.",
                   "On a term budget, `ExpansionBudgetExceeded.partial` holds the unexpanded input (a valid expression). On a node budget, "
                   "`NodeBudgetExceeded.partial` holds the computed result, which is valid but larger than allowed.",
                   "Mathematica: `TimeConstrained`, `MemoryConstrained` play the same role."],
          setup=SETUP,
          examples={
              "Basic examples": ["Budget(seconds=0.5)",
                                 "try:\n    expand((x + y)**6, budget=Budget(nodes=10))\nexcept ws.errors.NodeBudgetExceeded as err:\n    out = (err.code, err.partial is not None)\nout",
                                 "try:\n    expand((x + y + z)**20, budget=Budget(terms=100))\nexcept ws.errors.ExpansionBudgetExceeded as err:\n    out = (err.code, err.partial)\nout"],
          },
          related=["budget", "time_limit", "errors", "expand"],
          guides=G),

    entry("time_limit", [("with time_limit(seconds): ...", "kernel calls in the block raise `TimeBudgetExceeded` once `seconds` have passed.")],
          details=[
              "Cooperative: long kernel loops (term loops, series coefficients, Gröbner bases, linear solvers, MZV "
              "reduction, polylog sums, …) check the deadline between steps. A single FLINT call (one large "
              "product or factorisation) is not interrupted, so the overshoot is bounded by the longest such call.",
              "The deadline belongs to the calling thread. Nested limits can only shorten the outer one; on exit "
              "the outer deadline is restored.",
              "`interrupt_all` from another thread stops the block's operations (as it stops any running operation).",
              "`budget(seconds=s)` passed to an operation does the same for that call.",
              "Mathematica: `TimeConstrained[expr, t]` (which returns `$Aborted` instead of raising).",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["with time_limit(1.0):\n    r = expand((x + y + 1)**10)\nterm_count(r)",
                                 "# raises\ng = expand((x + y + z + 1)**60)\nwith time_limit(0.01):\n    diff(g, x, 3)"],
              "Applications": ["# Try a cheap method under a deadline, fall back otherwise:",
                               "def attempt(e, seconds):\n    try:\n        with time_limit(seconds):\n            return diff(e, x, 3)\n    except ws.errors.TimeBudgetExceeded:\n        return None\n"
                               "attempt(g, 0.005) is None, attempt(x**5, 0.005)"],
          },
          algorithms="""
- Deadlines are thread-local; kernel loops poll a steady clock and a global interrupt epoch between
  steps (no signals, no thread cancellation), so every exception leaves the kernel in a consistent state.
""",
          related=["interrupt_all", "budget", "Budget", "errors", "set_threads"],
          guides=G),

    entry("memory_limit", [("with memory_limit(max_bytes): ...", "stops the enclosed calculation with MemoryBudgetExceeded when this process's resident memory exceeds max_bytes."),
                           ("memory_limit(max_bytes, interval=0.01)", "sets how often (seconds) the watchdog reads the resident memory.")],
          details=[
              "A soft guard: a watchdog thread reads the resident memory and, above the limit, aborts the calculation "
              "as `abort()` would. The calculation stops at its next cooperative check and the scope raises "
              "`errors.MemoryBudgetExceeded` (E_BUDGET_MEMORY, with `data` resident_bytes and max_bytes), instead of "
              "the operating system killing the process.",
              "The limit is on the whole process, including data held before the scope; set it relative to "
              "`resident_memory()`. Memory can overshoot by what is allocated within one interval.",
              "A single FLINT call (one large elimination) finishes before it can stop, so size such calls in advance: "
              "the exact matrix routines check a `max_bytes=` estimate before eliminating.",
              "Raises E_UNSUPPORTED_DOMAIN where the platform does not report resident memory (macOS and Linux do).",
          ],
          setup=SETUP,
          examples={"Basic examples": ["with memory_limit(resident_memory() + 2**30):\n    r = matrix_rank([[1, 2], [3, 4]])\nr",
                                       "with memory_limit(resident_memory() + 2**30, interval=0.05):\n    r = expand((x + y)**5)\nr"]},
          related=["resident_memory", "time_limit", "abort", "errors"]),
    entry("resident_memory", [("resident_memory()", "the current resident memory of this process in bytes, or -1 where the platform does not report it.")],
          details=["Current, not peak (the peak is `resource.getrusage(resource.RUSAGE_SELF).ru_maxrss`). Read from the "
                   "kernel's task information on macOS and /proc/self/statm on Linux."],
          setup=SETUP, examples={"Basic examples": ["resident_memory() > 0"]}, related=["memory_limit"]),
    entry("interrupt_all", [("interrupt_all()", "makes every running kernel operation, in any thread, stop at its next check.")],
          details=[
              "Running operations raise `TimeBudgetExceeded(\"operation interrupted\")`; operations started "
              "afterwards are not affected.",
              "Every kernel call that releases the Python GIL marks itself as an operation, so it observes the "
              "interrupt with or without a `time_limit`; checks sit between steps, so a single large FLINT call "
              "finishes first.",
              "Mathematica: `Abort[]`.",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["import threading, time\ng = expand((x + y + z + 1)**60)\nresult = []\n"
                                 "def work():\n    try:\n        expand(g * (x - y + 1)**30)\n        result.append('finished')\n"
                                 "    except ws.errors.TimeBudgetExceeded as err:\n        result.append(str(err))\n"
                                 "t = threading.Thread(target=work)\nt.start(); time.sleep(0.05); interrupt_all(); t.join()\nresult"],
          },
          related=["time_limit", "budget", "errors"],
          guides=G),

    entry("set_threads", [("set_threads(n)", "the number of worker threads used by the parallel kernels (1 ≤ n ≤ 1024).")],
          details=["The default is min(hardware threads, 4). Results are byte-identical for every thread count; only "
                   "speed changes.",
                   "Parallel kernels: expansion of sums with at least 64 terms, large algebra products, Jacobians "
                   "with at least 10^5 entries, MZV reduction across primes, compiled batch evaluation. Operations "
                   "with little work per term (`substitute`, `diff`) stay serial.",
                   "Python threads calling the kernel concurrently are independent of this setting (the GIL is "
                   "released by long kernel calls).",
                   "Mathematica: `$ProcessorCount`-based parallelism has no direct equivalent."],
          setup=SETUP,
          examples={
              "Basic examples": ["old = get_threads()\nset_threads(1)\na = serialize(expand((x + y + z + 1)**12))\n"
                                 "set_threads(old)\nb = serialize(expand((x + y + z + 1)**12))\na == b"],
              "Possible issues": ["# raises\nset_threads(0)"],
          },
          related=["get_threads", "time_limit", "serialize"],
          guides=G),

    entry("get_threads", [("get_threads()", "the current number of worker threads.")],
          details=["The value set by `set_threads(n)`; by default min(hardware threads, 4).",
                   "Results never depend on it (see `set_threads`), so it is safe to save, change and restore."],
          examples={"Basic examples": ["get_threads() >= 1"]},
          related=["set_threads"],
          guides=G),

    entry("capabilities", [("capabilities()", "a dict describing what the installed version implements (feature detection).")],
          details=["Keys: `version`, `digest_scheme` (`wolfsymb-digest-v1`), `serialization_schema` (1), `functions` "
                   "(name → available), `function_catalogue` (where the catalogue of built-in heads is: "
                   "`wolfsymb.function_catalogue()`), `neural_runtime` (bool), `abort` (the properties of the abort "
                   "API: request-scoped, inherited by parallel workers, context preserved, no resumption of a native "
                   "stack, no hard interruption of foreign calls) and `limits` (short notes on known limitations).",
                   "Clients (notebooks, the Mathematica bridge, agents) should test `capabilities()['functions']` "
                   "rather than the version number."],
          examples={
              "Basic examples": ["c = capabilities()\nc['version'], c['digest_scheme'], c['serialization_schema']",
                                 "c['functions']['equivalent'], len(c['functions'])"],
          },
          related=["digest", "serialize", "errors"],
          guides=G),

    # ======================================================================= errors
    entry("help", [("help(name)", "prints the usage card: the call forms, the main options, one example."),
                   ("help(name, full=True)", "prints everything: details, options, conventions, errors, all examples."),
                   ("help(\"*pattern*\")", "lists the functions whose names (or aliases) match, with their summaries.")],
          summary="Prints help on a function, a glob of names, or (for other objects) Python's help.",
          details=["Names are matched case-insensitively and through aliases: Mathematica names (`Integrate`), "
                   "script names (`trigExpand`) and siblings documented on one page (`besselY` → `besselJ`).",
                   "An unknown name prints the nearest names (\"did you mean\").",
                   "The same views: `?name`, `??name`, `?*pat*` and `?? words` in the REPL, `help(f)` in scripts, "
                   "`wolfsymb help NAME [--full] [--json]` on the command line. IPython's `?` shows the docstrings, "
                   "which every export has.",
                   "The content is the reference index `_help.json` shipped in the package (schema wolfsymb-help/1)."],
          aliases=["Information"],
          examples={"Basic examples": ["help('ellipticK')", "help('*elliptic*')"],
                    "Scope": ["help('Integrate')  # the Mathematica name", "help('integrat')"]},
          related=["info", "names", "search", "options", "guide", "explain"], guides=G),
    entry("info", [("info(name)", "the help entry of a function as an object: `.usage`, `.options`, `.examples`, "
                                  "`.to_json()`; it renders as the full page in notebooks."),
                   ("info(f)", "the same for a function object (`info(integrate)`); its name is looked up.")],
          summary="The help entry of a function as an object (Markdown in notebooks, JSON for programs).",
          details=["The result is a `HelpEntry`. Its attributes are the fields of the reference record: `name`, `summary`, "
                   "`usage` (a list of [form, meaning]), `details`, `options` ({name: {type, default, doc}}), `returns`, "
                   "`conventions`, `errors` ({code: when}), `aliases`, `category`, `related`, `status`, `trust`, "
                   "`examples` (by section, with the real outputs) and `numerics` (domain, branch and evaluators of "
                   "built-in heads).",
                   "`print(e)` and `repr(e)` give the usage card; `e.markdown()` (and the notebook display) the full "
                   "page; `e.to_json()` the record as a dict, the same data as `wolfsymb help NAME --json`.",
                   "Names resolve as in `help`: case-insensitively, through script names, Mathematica names and "
                   "siblings documented on one page. An unknown name raises `KeyError` whose message lists the "
                   "nearest names.",
                   "In scripts `info(name)` returns the full page as text."],
          examples={"Basic examples": ["e = info('integrate')\ne.summary", "sorted(info('series').options)",
                                       "info('besselY').name  # documented with besselJ"],
                    "Scope": ["info(integrate).usage[0]", "info('Integrate').name  # the Mathematica name",
                              "sorted(info('integrate').to_json())[:6]"],
                    "Possible issues": ["# raises: an unknown name lists the nearest ones\ninfo('integrat')"]},
          related=["help", "options", "search"], guides=G),
    entry("names", [("names(pattern=\"*\")", "the function names matching a glob pattern (`*`, `?`), case-insensitive, aliases included.")],
          summary="Function names matching a glob pattern.",
          details=["Matches the names of the reference records and their WolfSymb-style aliases (script names and "
                   "siblings such as `besselY`), case-insensitively; `*` matches any run of characters and `?` one "
                   "character. The result is sorted.",
                   "Mathematica names (`Integrate`) resolve in `help` and `info` but are not listed by `names`, so the "
                   "list contains each WolfSymb spelling once.",
                   "Module functions are listed with their module (`hypergeom.hyper_plan`, `polylog.hpl`).",
                   "REPL: `?*pattern*`; CLI: `wolfsymb help '*pattern*'`."],
          aliases=["Names"],
          examples={"Basic examples": ["names('elliptic*')", "names('*sqrt*')"],
                    "Scope": ["names('hypergeom.hyper_s*')", "names('carlsonR?')"]},
          related=["help", "search", "info"], guides=G),
    entry("search", [("search(query, limit=10)", "the functions ranked by a full-text match: names and aliases first, then "
                                                 "summaries, usage, details, options and conventions; [(name, summary)].")],
          summary="Full-text search over the reference.",
          details=["An exact name or alias (including Mathematica names) ranks first. The rest is ranked by BM25 over "
                   "names, summaries, usage forms, guide sections, details and option texts, with word stems "
                   "(plurals, -ing, -ed), a few synonyms (`ode` → dsolve, `logarithm` → log, `antiderivative` → "
                   "integrate, `taylor` → series) and typo-tolerant matching of single words.",
                   "Results that cover all query words rank higher; module-qualified helpers and classes come after "
                   "the plain functions.",
                   "The same ranking answers the REPL's `?? words`, `wolfsymb help --search WORDS` and the MCP "
                   "server's `search` tool."],
          examples={"Basic examples": ["search('natural logarithm', 3)", "search('elliptic integral third kind', 3)"],
                    "Scope": ["search('Integrate', 1)  # a Mathematica name", "search('taylor', 2)",
                              "search('besel', 2)  # a typo"]},
          related=["help", "names", "info"], guides=G),
    entry("options", [("options(name)", "the options of a function: {name: {\"type\", \"default\", \"doc\"}}.")],
          summary="The options of a function with their types, defaults and meanings.",
          details=["Options are the keyword parameters that have defaults, read from the implementation's signature "
                   "and documented in the reference; positional arguments shown in the usage forms are not options.",
                   "Each value is a dict with `type` (may be empty), `default` (JSON-compatible, or its repr) and "
                   "`doc`.",
                   "Passing an unknown option to an exported function raises `UsageError` (`E_USAGE`) whose hint "
                   "lists the valid options and the nearest one.",
                   "Accepts a name, an alias or the function object; unknown names raise `KeyError`."],
          aliases=["Options"],
          examples={"Basic examples": ["options('integrate')['backend']", "sorted(options('series'))"],
                    "Possible issues": ["# raises: a misspelt option is a UsageError with the valid ones in its hint\n"
                                        "x = symbol('x')\nintegrate(x, x, asume='x > 0')"]},
          related=["help", "info", "errors"], guides=G),
    entry("guide", [("guide()", "the list of guides."), ("guide(name)", "one guide: its sections and functions.")],
          summary="The guides (task-oriented overviews) and their functions.",
          details=["`guide()` returns one line per guide, `name: title`; `guide(name)` returns the guide's title, "
                   "summary and sections with every function and its summary, as text.",
                   "The guides are the same as the reference's guide pages (docs_external/reference/guide-*.md). "
                   "An unknown name raises `KeyError` listing the guides."],
          examples={"Basic examples": ["print(guide())", "print(guide('integration'))"]},
          related=["help", "names"], guides=G),
    entry("explain", [("explain(code)", "what an error or message code means: its class, causes, fixes and page."),
                      ("explain(\"General::spell1\")", "Mathematica message tags are accepted for the message codes.")],
          summary="The meaning, causes and fixes of an error code (E_*) or a message code (W_*).",
          details=["Error codes (`E_ARITY`, `E_NOT_ELEMENTARY`, …) come from the registry `wolfsymb.diagnostics.ERRORS`: "
                   "the text gives the class with its bases, the meaning, typical causes, fixes and the page "
                   "docs_external/errors/<code>.md.",
                   "Message (warning) codes (`W_SPELL`, `W_PRINCIPAL`, …) and their Mathematica tags give the meaning "
                   "and how to suppress the message (`messages.off(code)`, `messages.quiet(code)`).",
                   "Every error payload names its code (`err.code`, `err.to_dict()['code']`), so `explain` is the step "
                   "after catching an error. CLI: `wolfsymb explain CODE [--json]`; the MCP server has an `explain` "
                   "tool.",
                   "An unknown code raises `KeyError`."],
          examples={"Basic examples": ["print(explain('E_ARITY'))"],
                    "Scope": ["print(explain('W_PRINCIPAL'))", "print(explain('General::spell1'))"],
                    "Applications": ["try:\n    parse('x +')\nexcept ws.errors.WolfSymbError as err:\n    "
                                     "text = explain(err.code)\nprint(text)"]},
          related=["errors", "messages", "help"], guides=G),

    entry("abort", [("abort(controller=None)", "requests a stop of the scope of `controller`, or without one of the "
                                                 "innermost running scope; True when a request was made."),
                    ("AbortController()", "a one-shot, thread-safe handle; `.abort()` requests the stop, `.requested` "
                                          "tells whether it was requested."),
                    ("with abort_scope(controller): ...", "runs the block so that `controller.abort()` (from any "
                                                          "thread) stops it with `OperationAborted`."),
                    ("check_abort()", "a cancellation checkpoint for Python code running inside a scope.")],
          summary="Requests a targeted cooperative stop of the running calculation; the session keeps its state.",
          details=["Aborting unwinds the current calculation only: the kernel, immutable expressions, declarations and "
                   "completed assignments stay usable, and the next calculation runs in the same context. It is not a "
                   "process kill and not a pause: an aborted calculation cannot be resumed.",
                   "The stop raises `OperationAborted` (`E_ABORTED`), which derives from `KeyboardInterrupt`, not from "
                   "`Exception`, so ordinary `except Exception` fallbacks inside algorithms do not swallow it. Catch it "
                   "at an evaluation boundary.",
                   "A handle is one-shot: create a new `AbortController` for each calculation. A request made before "
                   "the scope is entered is seen when it starts. Nested scopes inherit the outer cancellation and "
                   "restore the previous scope on exit. Native parallel workers inherit the handle.",
                   "`abort()` without a handle outside any scope returns False and never interrupts unrelated work "
                   "(unlike the process-wide `interrupt_all()`). Deadlines are separate: `time_limit` and "
                   "`Budget(seconds=...)` raise `TimeBudgetExceeded` (`E_BUDGET_TIME`).",
                   "Cancellation is cooperative: a single FLINT/Arb call without checkpoints may finish before the "
                   "stop is seen. Completed side effects (files, mutable containers) are not rolled back.",
                   "`.ws` scripts use `abort()`; every `Interpreter.run` has its own scope, so the statements before "
                   "`abort()` keep their bindings. In WFolio the Stop button of a persistent WolfSymb cell uses the "
                   "same mechanism.",
                   "See [abort and continuation](../abort-and-continue.md) for the C++ API, notebook controls and limits."],
          options={"controller": {"type": "AbortController | None", "default": None,
                                  "doc": "the scope to stop; None stops the innermost running scope"}},
          returns="`abort`: True when a stop was requested, False when there is no scope to stop. `abort_scope` yields "
                  "its controller.",
          errors={"E_ABORTED": "raised in the stopped calculation (an `OperationAborted`, a `KeyboardInterrupt`)"},
          examples={
              "Basic examples": ["ctl = AbortController()\nctl.abort()   # requested before the scope: seen when it starts\n"
                                 "try:\n    with abort_scope(ctl):\n        expand((1 + symbol('x'))**200)\n"
                                 "except errors.OperationAborted as err:\n    result = err.code\nresult",
                                 "abort()   # no running scope: nothing to stop"],
              "Scope": ["# From another thread: the calculation stops at its next checkpoint.",
                        "import threading, time\nx, y = symbols('x y')\nctl = AbortController()\n"
                        "threading.Timer(0.05, ctl.abort).start()\ntry:\n    with abort_scope(ctl):\n"
                        "        while True:\n            check_abort()\n            time.sleep(0.01)\n"
                        "except errors.OperationAborted:\n    stopped = True\nstopped, ctl.requested",
                        "# The session continues with the same symbols:",
                        "diff(x**3 * y, x)"],
              "Properties and relations": ["issubclass(errors.OperationAborted, KeyboardInterrupt), "
                                           "issubclass(errors.OperationAborted, Exception)"],
          },
          related=["interrupt_all", "time_limit", "budget", "errors"],
          guides=G),

    entry("errors", [("wolfsymb.errors.WolfSymbError", "the base class of every WolfSymb error; `.code` is a stable machine code."),
                     ("wolfsymb.errors.<Name>", "the specific error classes listed below.")],
          module="wolfsymb.errors",
          details=[
              "Every error carries a stable code in `.code`, part of the versioned API: match on the class or the "
              "code, not on the message.",
              "Each class also derives from the closest built-in exception, so `except ZeroDivisionError`, "
              "`except ValueError` or `except TypeError` keep working.",
              "Budget errors carry `.partial`: a valid, possibly incompletely reduced result (for "
              "`ExpansionBudgetExceeded`, the unexpanded input; for `NodeBudgetExceeded`, the oversized result), or `None`.",
              "The classes:\n\n" + ERROR_TABLE.strip(),
              "`OperationAborted` (`E_ABORTED`) is an intentional cancellation signal and derives from "
              "`KeyboardInterrupt`, not `WolfSymbError`/`Exception`. Catch it at an evaluation boundary. See "
              "[abort](abort.md).",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["try:\n    x / 0\nexcept ws.errors.WolfSymbError as err:\n    out = (type(err).__name__, err.code)\nout",
                                 "try:\n    x / 0\nexcept ZeroDivisionError:\n    out = 'caught as ZeroDivisionError'\nout"],
              "Scope": ["{n: getattr(ws.errors, n).code for n in ws.errors.__all__ if n.endswith('Error')}"],
              "Applications": ["# Dispatch on the code:",
                               "def safe(fn, *args):\n    try:\n        return fn(*args)\n    except ws.errors.WolfSymbError as err:\n        return err.code\n"
                               "safe(parse, 'x +'), safe(number, 0.5), safe(function, 'sin', 2)"],
          },
          related=["Budget", "time_limit", "parse", "deserialize", "Context"],
          guides=G),

    # ======================================================================= interchange
    entry("to_sympy", [("to_sympy(e)", "the expression as a SymPy expression.")],
          details=[
              "Converts numbers (Gaussian rationals to `a + b*I`), symbols (by name), `pi`, `EulerGamma`, sums, "
              "products, powers, the built-in functions (`Gamma` → `gamma`, `stieltjesGamma` → `stieltjes`, …) "
              "and user functions (`Function(name)`).",
              "Derivatives of user functions become `Derivative(f(x), x)` at distinct symbol arguments, and "
              "`Subs(Derivative(...), ...)` elsewhere.",
              "Heads SymPy does not know (`mzv`, `eta`, `hpl`, …) become undefined SymPy functions of the same "
              "name, which `from_sympy` reads back. The noncommutative product becomes a product of "
              "noncommutative symbols.",
              "Symbol assumptions are not transferred. SymPy evaluates on construction, so the SymPy form may "
              "differ from the WolfSymb one (never the value).",
              "Requires SymPy (optional dependency).",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["to_sympy((x + 1)**2/(y - 2) + pi*sin(x) - I*x/3)", "type(to_sympy(x))"],
              "Scope": ["to_sympy(gamma(x) + EulerGamma + E)", "to_sympy(diff(f(x), x)), to_sympy(substitute(diff(f(x), x), {x: 0}))",
                        "to_sympy(zeta(3) + zeta(3, 5))"],
              "Properties and relations": ["e = (x + 1)**2/(y - 2) + sin(x)\nfrom_sympy(to_sympy(e)) == e"],
          },
          algorithms=SYMPY_CREDITS,
          related=["from_sympy", "to_form", "to_mathematica"],
          guides=G),

    entry("from_sympy", [("from_sympy(s)", "a SymPy expression (or a string SymPy can sympify) as a WolfSymb expression."),
                         ("from_sympy(s, context=ctx)", "builds it in the context `ctx`.")],
          details=[
              "Converts integers, rationals, `I`, `pi`, `E` (to `exp(1)`), `EulerGamma`, symbols, sums, products, "
              "powers, the supported built-in functions, undefined functions (declared with their arity), "
              "`Derivative` and `Subs`.",
              "Floats raise `ExactnessError`; other SymPy objects (`oo`, special functions outside the vocabulary, "
              "matrices) raise `ValueError`.",
              "SymPy assumptions are dropped (`Symbol('x', positive=True)` becomes the plain symbol `x`).",
              "Sums and products are built in one step with `add` and `mul`.",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["import sympy as sp\nfrom_sympy(sp.sympify('x**2 + sin(x) + gamma(y)/3 + pi + E + I'))",
                                 "from_sympy('sqrt(8)*x')"],
              "Scope": ["from_sympy(sp.Function('chi')(sp.Symbol('x')).diff(sp.Symbol('x')))",
                        "from_sympy(sp.Rational(1, 3)*sp.Symbol('t', positive=True)).args[1].assumptions"],
              "Possible issues": ["# raises\nfrom_sympy(sp.Float(1.5)*sp.Symbol('x'))", "# raises\nfrom_sympy(sp.besselj(0, sp.Symbol('x')))"],
          },
          algorithms=SYMPY_CREDITS,
          related=["to_sympy", "from_form", "from_mathematica"],
          guides=G),

    entry("to_form", [("to_form(e)", "a FORM program that defines `Local F = e;` and prints it."),
                      ("to_form(e, name=\"G\")", "uses the expression name `G`.")],
          details=[
              "The program declares the free symbols (`Symbols ...;`) and the function heads as commuting functions "
              "(`CFunctions ...;`), then `Local name = ...;`, `Print;` and `.end`.",
              "`I` and `pi` are written as FORM's `i_` and `pi_`; the expression is the Surface text without spaces.",
              "FORM works with polynomials in symbols, with integer powers; denominators other than numbers and "
              "symbol powers, fractional powers (`sqrt`) and built-in names that FORM spells differently are written "
              "as WolfSymb prints them, so such expressions need adapting before FORM accepts them.",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["print(to_form(expand((x + I*y)**3) + pi*f(x)))"],
              "Scope": ["print(to_form(x**2 + f(y), name='G'))"],
          },
          algorithms=FORM_CREDITS,
          related=["from_form", "to_sympy", "to_text"],
          guides=G),

    entry("from_form", [("from_form(text)", "the expression in FORM output `F = expression;` (or a bare expression)."),
                        ("from_form(text, context=ctx)", "builds it in the context `ctx`.")],
          details=["Strips the `name =` prefix and the final `;`, joins lines, maps `i_` → `I` and `pi_` → `pi`, and "
                   "reads the rest as FacetIR Surface (so unknown functions are declared on the fly).",
                   "Exact rational coefficients (`1/2*x`) are read exactly."],
          setup=SETUP,
          examples={
              "Basic examples": ["from_form('F = 2*x*y + i_*pi_ + x^2;')",
                                 "from_form('''   F =\n      x^3 + 3*i_*x^2*y - 3*x*y^2\n       - i_*y^3;''')"],
              "Scope": ["from_form('1/2*x + f(x)^2')"],
              "Properties and relations": ["e = expand((x + I*y)**3)\nfrom_form('F = ' + to_form(e).split('Local F = ')[1].split(';')[0] + ';') == e"],
          },
          algorithms=FORM_CREDITS,
          related=["to_form", "from_sympy", "parse"],
          guides=G),
]

ENTRIES += [
    entry("import_", [("import_(e, context)", "the same expression in another context (symbols, functions and constants are re-created there).")],
          details=["Expressions of different contexts never combine (`ContextMismatchError`); `import_` moves one across.",
                   "The constants `I`, `pi`, `E`, `EulerGamma` live in the default context: `import_(pi, c)` gives π in `c`.",
                   "Implemented through the deterministic CBOR form (`serialize` / `deserialize`), which also backs `pickle` and `copy`."],
          examples={"Basic examples": ["c = context(gauge='Feynman')\nx = symbol('x', context=c)\nimport_(pi, c) * x",
                                       "(import_(sin(symbol('y')) + 1, c)).context == c"],
                    "Possible issues": ["# raises: without import_, expressions of two contexts do not combine\nsymbol('x', context=context(gauge='Feynman')) + symbol('x')"]},
          related=["context", "serialize", "deserialize", "Context"], guides=["core"]),
]

ENTRIES += [
    entry("messages", [("messages.off(code, ...)", "suppresses these messages from now on (codes `W_*` or Mathematica tags)."),
                       ("messages.on(code, ...)", "shows them again."),
                       ("with messages.quiet(code, ...): ...", "suppresses them inside the block (all messages without arguments)."),
                       ("with messages.collect() as seen: ...", "collects the messages raised inside the block as "
                                                                "`WolfSymbWarning` objects instead of warning.")],
          module="wolfsymb.messages", impl="wolfsymb.messages",
          summary="Warnings (messages) with stable codes such as W_SPELL or W_PRINCIPAL, and how to silence or collect them.",
          details=["A message is a `WolfSymbWarning` (a `UserWarning`) with `.code`, `.text`, `.where`, `.data` and "
                   "`.to_dict()` (the payload `{code, message, where, data}`). It reports something the result depends "
                   "on without being an error: a principal value, a numerically identified closed form, a heuristic "
                   "value, a likely typo.",
                   "Without a collector a message goes to Python's `warnings` module, so `warnings.filterwarnings` and "
                   "pytest's `-W` apply. Scripts collect the messages per statement and print each once with its code "
                   "(`warning: file:line: W_SPELL: ...`); `wolfsymb run --json` puts them in the statement records.",
                   "Codes are plain (`W_SPELL`); Mathematica tags are accepted as aliases (`General::spell1`, "
                   "`Integrate::idiv`, `N::meprec`). `explain(code)` gives the meaning. The table of codes is in "
                   "[the error and message codes](../errors/index.md).",
                   "`messages.MESSAGES` maps each code to (meaning, Mathematica tags); `messages.resolve(tag)` gives the "
                   "plain code and raises `KeyError` for unknown codes.",
                   "`off` is global to the process; `quiet` is scoped and nests."],
          examples={
              "Basic examples": ["sorted(messages.MESSAGES)[:6]",
                                 "with messages.collect() as seen:\n    integrate(cos(symbol('t'))/(symbol('t') - 1), "
                                 "symbol('t'), -oo, oo)\n[m.code for m in seen]"],
              "Scope": ["messages.resolve('General::spell1'), messages.resolve('Integrate::idiv')",
                        "import warnings\nwith warnings.catch_warnings(record=True) as caught:\n    warnings.simplefilter('always')\n"
                        "    with messages.quiet('W_PRINCIPAL'):\n        integrate(cos(symbol('t'))/(symbol('t') - 1), symbol('t'), -oo, oo)\n"
                        "[str(w.message) for w in caught]",
                        "messages.off('W_SPELL'); messages.is_on('W_SPELL')",
                        "messages.on('W_SPELL'); messages.is_on('W_SPELL')"],
              "Properties and relations": ["print(explain('W_IDENTIFIED'))"],
          },
          aliases=["messages.off", "messages.on", "messages.quiet", "messages.collect", "WolfSymbWarning"],
          related=["explain", "errors", "help"], guides=G),

    entry("stieltjesGamma", [("stieltjesGamma(n)", "the Stieltjes constant γ_n, the coefficients of the Laurent "
                                                   "series ζ(s) = 1/(s − 1) + Σ (−1)^n γ_n (s − 1)^n / n!.")],
          summary="The Stieltjes constants γ_n (Laurent coefficients of ζ at s = 1); γ_0 is Euler's constant.",
          details=["Python: `stieltjes_gamma(n, a=None)`; scripts: `stieltjesGamma(n)` or `stieltjesGamma(n,a)`; Mathematica: `StieltjesGamma[n,a]`.",
                   "The generalized constant gamma_n(a) is the regular Laurent coefficient of Hurwitz zeta. The index is a nonnegative integer; the shift follows the principal Hurwitz-zeta branch. gamma_0(a)=-polygamma(0,a). General parameter derivatives remain formal.",
                   "`stieltjesGamma(0)` is `EulerGamma` at L0; other values stay symbolic. Numerical values (real, "
                   "certified; complex for a complex shift) come from Arb.",
                   "It appears in the series of `zeta` at s = 1."],
          examples={"Basic examples": ["parse('stieltjesGamma(0)'), parse('stieltjesGamma(1)')",
                                       "evaluate(parse('stieltjesGamma(1)'), backend='arb', digits=20)",
                                       "stieltjes_gamma(0,3), evaluate(stieltjes_gamma(1,3),backend='arb',digits=30)"],
                    "Applications": ["s = symbol('s')\nseries(zeta(s), s, 1, 2)"],
                    "Properties and relations": ["from_mathematica('StieltjesGamma[2]'), to_mathematica(parse('stieltjesGamma(2)'))"]},
          algorithms="Numerical values: Arb's `acb_dirichlet_stieltjes` (F. Johansson, I. V. Blagouchine, "
                     "\"Computing Stieltjes constants using complex integration\", Math. Comp. 88 (2019)).",
          related=["EulerGamma", "zeta", "series", "evaluate"], guides=G),

    entry("ncmul", [("ncmul(a, b, ...)", "the noncommutative product a·b·… (FacetIR head; Mathematica `a ** b`).")],
          summary="The noncommutative product head: the order of the factors is kept.",
          details=["A built-in variadic head of the kernel: build it with `parse(\"ncmul(a, b)\")` or "
                   "`from_mathematica(\"a ** b\")`; Mathematica's `NonCommutativeMultiply`. It is not a script "
                   "builtin (scripts declare nothing named `ncmul`).",
                   "`diff` applies the ordered product rule; `substitute` and `replace` keep the order. Products are "
                   "flattened but never reordered, so `ncmul(a, b)` and `ncmul(b, a)` differ.",
                   "Algebras with relations (`algebra`, `weyl_algebra`, …) use their own elements (`NCElement`) with "
                   "rewriting to a normal form; `ncmul` is the plain, relation-free product (it is what `NCElement.to_expr` "
                   "returns)."],
          examples={"Basic examples": ["e = parse('ncmul(a, b)')\ne, to_mathematica(e)",
                                       "parse('ncmul(a, b)') == parse('ncmul(b, a)')"],
                    "Scope": ["x = symbol('x')\nf, g = function('f', 1), function('g', 1)\n"
                              "diff(parse('ncmul(f(x), g(x))', symbols={'x': x}), x)",
                              "from_mathematica('a ** b ** c')"]},
          related=["mul", "algebra", "NCElement", "diff"], guides=G),

    entry("agent.describe_api", [("describe_api()", "the machine-readable API index (schema `wolfsymb-api/1`) as a dict; "
                                                    "CLI: `wolfsymb describe-api [-o api.json]`.")],
          module="wolfsymb.agent",
          summary="The whole API as data for programs and AI agents: functions with JSON Schemas, script builtins, error and message codes.",
          details=["Keys: `schema` (\"wolfsymb-api/1\"), `version`, `functions` (every reference record with "
                   "`parameters`, a JSON Schema of its arguments and options, its `surfaces` `python`/`script`, usage, "
                   "examples, error codes, aliases, status and trust), `guides`, `script` (the builtin table), "
                   "`errors` (the error registry with classes), `messages` (the warning codes), `error_payload` (the "
                   "fields of an error payload) and `introspection` (`describe`, `stats`, `poly_info`, `domain_info`: "
                   "how to inspect values without printing them).",
                   "Generated from the same records as `help` and the reference pages (`_help.json`), so it never "
                   "disagrees with them.",
                   "See [WolfSymb for AI agents](../agents.md) for the digest, the MCP server and the recovery pattern."],
          examples={"Basic examples": ["from wolfsymb.agent import describe_api\napi = describe_api()\napi['schema'], len(api['functions']) > 400",
                                       "sorted(api['functions']['integrate'])[:8]"]},
          related=["agent.digest", "help", "info", "capabilities"], guides=G),

    entry("agent.digest", [("digest()", "the compact agent digest (`llms.txt`): one line per function, grouped by guide, "
                                        "under 40 KB; CLI: `wolfsymb digest [-o FILE]`.")],
          module="wolfsymb.agent",
          summary="The compact text digest of the API (docs_external/llms.txt) for an agent's context.",
          details=["Each line is `signature — summary`, grouped by the reference guides, with a short header on how to "
                   "get full cards (`wolfsymb help NAME --json`, the MCP `spec` tool) and on the error payload.",
                   "Not to be confused with `wolfsymb.digest(e)`, the stable hash of an expression.",
                   "`tools/build_reference.py` writes it to docs_external/llms.txt."],
          examples={"Basic examples": ["from wolfsymb.agent import digest as api_digest\ntext = api_digest()\n"
                                       "len(text.encode()) < 40_000, text.splitlines()[0]"],
                    "Options": ["len(api_digest(limit=20_000).encode()) < 20_000"]},
          related=["agent.describe_api", "digest", "help"], guides=G),
]


# Script (.ws) examples for the names that scripts share with the Python functions.
WS_SCRIPTS = {
    'abort': 'help("abort")',
    'explain': 'explain("E_ARITY")',
    'guide': 'guide("scripts")',
    'help': 'help("diff")',
    'info': 'info("integrate")',
    'names': 'names("series")',
    'options': 'options("integrate")',
    'search': 'search("bessel")',
}
for _e in ENTRIES:
    if _e.name in WS_SCRIPTS:
        _e.examples.setdefault("Scripts", []).append("%ws\n" + WS_SCRIPTS[_e.name])


# One explicit call for every documented option (tests/unit/test_reference_examples_coverage.py).
OPTION_EXAMPLES = {
    'deserialize': ['deserialize(serialize(x + 1), validate=True)'],
    'equivalent': ["equivalent((x + 1)**2, x**2 + 2*x + 1, method='auto')"],
    'from_mathematica': ["from_mathematica('a + b', symbols={'a': x}, strict=False)"],
    'help': ["help('diff', full=False)", 'help(obj=None)'],
    'latex': ['latex(x**2/y, page_width=None)'],
    'names': ["names(pattern='*Series*')"],
    'search': ["search('bessel', limit=1)"],
    'serialize': ['len(serialize(x + 1, schema_version=1))'],
    'substitute': ['substitute(x + y, {x: y, y: x}, simultaneous=True)'],
    'budget': ['budget(nodes=1000)', 'budget(terms=50, seconds=2.0, nodes=10**6)'],
    'abort': ['ctl = AbortController()\ntry:\n    with abort_scope(ctl):\n        abort(controller=ctl)\nexcept KeyboardInterrupt as err:\n    outcome = type(err).__name__\n(outcome, ctl.requested)'],
}
for _e in ENTRIES:
    if _e.name in OPTION_EXAMPLES:
        _e.examples.setdefault("Options", []).extend(OPTION_EXAMPLES[_e.name])
