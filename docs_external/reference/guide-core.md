# Expressions, syntax and contexts

The scalar kernel: immutable, hash-consed expressions over exact numbers in Q(i), built through
the L0 normal form; contexts and function heads; text in the FacetIR projections, Mathematica
syntax and LaTeX; deterministic CBOR serialisation and digests; structural access, substitution
and replacement; tri-state equivalence; time budgets and interrupts; the error taxonomy; and
interchange with SymPy and FORM.

## Building expressions

- [`symbol`](symbol.md) — the scalar symbol called `name` in the default context.
- [`symbols`](symbols.md) — a tuple of symbols, in the order given (spaces or commas separate names).
- [`function`](function.md) — the user function head `name` taking `arity` arguments (default context).
- [`FunctionHead`](FunctionHead.md) — the class of function heads returned by `function`; calling one builds a call.
- [`add`](add.md) — the sum of the terms in one step.
- [`mul`](mul.md) — the product of the factors in one step.
- [`Expr`](Expr.md) — the class of WolfSymb expressions: immutable, hash-consed nodes of one context.
- [`canonical`](canonical.md) — the L0 normal form of `e`; the identity on every constructed expression.

## Numbers and constants

- [`number`](number.md) — the exact integer `n`.
- [`rational`](rational.md) — the normalised exact fraction p/q of two integers.
- [`I`](I.md) — the imaginary unit i, an exact number with I**2 = −1.
- [`pi`](pi.md) — the constant π.
- [`E`](E.md) — Euler's number e, represented as the call `exp(1)`.
- [`EulerGamma`](EulerGamma.md) — the Euler–Mascheroni constant γ_E = 0.5772…
- [`oo`](oo.md) — positive infinity, as a limit value and as an expansion point.
- [`zoo`](zoo.md) — complex infinity: |f| → ∞ with no known direction (a limit value).
- [`Indeterminate`](Indeterminate.md) — the limit does not exist (one-sided limits differ, or an oscillation persists).

## Contexts

- [`Context`](Context-class.md) — the class of contexts: immutable settings that every expression belongs to.
- [`context`](context.md) — the immutable context with these conventions (characteristic 0).
- [`default_context`](default_context.md) — the context used when no context is given.
- [`import_`](import_.md) — the same expression in another context (symbols, functions and constants are re-created there).

## Text, Mathematica, LaTeX and serialisation

- [`parse`](parse.md) — the expression written in `text` (FacetIR Surface by default).
- [`to_text`](to_text.md) — `e` in the FacetIR Surface projection.
- [`to_mathematica`](to_mathematica.md) — `e` in Mathematica InputForm.
- [`from_mathematica`](from_mathematica.md) — the expression written in Mathematica syntax (InputForm or FullForm).
- [`latex`](latex.md) — LaTeX source for `e` (output only).
- [`set_syntax`](set_syntax.md) — print expressions in FacetIR Surface (the default) and parse Surface by default.
- [`get_syntax`](get_syntax.md) — the current display syntax, "facet" or "mathematica".
- [`syntax`](syntax.md) — switches the display and parse syntax inside the block and restores it afterwards.
- [`serialize`](serialize.md) — deterministic bytes (CBOR, schema version 1) encoding `e` and its context.
- [`deserialize`](deserialize.md) — the expression encoded by `serialize`, in its original context.
- [`digest`](digest.md) — a stable SHA-256 hex digest of the L0 form of `e`.

## Structure and inspection

- [`Expr.kind`](Expr.kind.md) — the node kind of `e`: "number", "constant", "symbol", "call", "pow", "mul" or "add".
- [`Expr.args`](Expr.args.md) — the list of direct subexpressions of `e`, in canonical order.
- [`Expr.head`](Expr.head.md) — the `FunctionHead` of a call.
- [`Expr.to_python`](Expr.to_python.md) — the value of a real rational number as a Python `int` or `Fraction`.
- [`free_symbols`](free_symbols.md) — the set of symbols occurring in `e`.
- [`terms`](terms.md) — the first 50 top-level terms of a sum, in canonical order.
- [`term_count`](term_count.md) — the number of top-level terms of a sum (1 for anything else), in O(1).
- [`leaf_count`](leaf_count.md) — Mathematica's LeafCount of `e`.
- [`describe`](describe.md) — a compact summary of `e` as a dict, instead of the full expression.
- [`stats`](stats.md) — structural statistics of `e` from one traversal, without rendering it.
- [`subexpr`](subexpr.md) — the subexpression of `e` at `path`, a sequence of indices into `Expr.args`.

## Substitution and rewriting

- [`substitute`](substitute.md) — replaces the symbols s1, s2, … by v1, v2, … simultaneously.
- [`replace`](replace.md) — replaces every occurrence of the subtree `old` in `e` by `new`.
- [`replace_at`](replace_at.md) — replaces only the subexpression at `path` by `value`.
- [`rebuild`](rebuild.md) — a node of the same kind (and head) as `like` built from a new argument list.

## Equality and equivalence

- [`equivalent`](equivalent.md) — `True` if a = b is proved, `False` if refuted with a witness, `Unknown` otherwise.
- [`Unknown`](Unknown.md) — the third truth value: the kernel could not decide.

## Budgets, interrupts and threads

- [`budget`](budget.md) — an immutable `Budget` (None means unlimited).
- [`Budget`](Budget-class.md) — an immutable resource budget for one operation.
- [`time_limit`](time_limit.md) — kernel calls in the block raise `TimeBudgetExceeded` once `seconds` have passed.
- [`memory_limit`](memory_limit.md) — stops the enclosed calculation with MemoryBudgetExceeded when this process's resident memory exceeds max_bytes.
- [`resident_memory`](resident_memory.md) — the current resident memory of this process in bytes, or -1 where the platform does not report it.
- [`interrupt_all`](interrupt_all.md) — makes every running kernel operation, in any thread, stop at its next check.
- [`abort`](abort.md) — requests a stop of the scope of `controller`, or without one of the innermost running scope; True when a request was made.
- [`set_threads`](set_threads.md) — the number of worker threads used by the parallel kernels (1 ≤ n ≤ 1024).
- [`get_threads`](get_threads.md) — the current number of worker threads.
- [`capabilities`](capabilities.md) — a dict describing what the installed version implements (feature detection).

## Errors

- [`errors`](errors.md) — the base class of every WolfSymb error; `.code` is a stable machine code.

## Help and documentation

- [`help`](help.md) — prints the usage card: the call forms, the main options, one example.
- [`info`](info.md) — the help entry of a function as an object: `.usage`, `.options`, `.examples`, `.to_json()`; it renders as the full page in notebooks.
- [`names`](names.md) — the function names matching a glob pattern (`*`, `?`), case-insensitive, aliases included.
- [`search`](search.md) — the functions ranked by a full-text match: names and aliases first, then summaries, usage, details, options and conventions; [(name, summary)].
- [`options`](options.md) — the options of a function: {name: {"type", "default", "doc"}}.
- [`guide`](guide.md) — the list of guides.
- [`explain`](explain.md) — what an error or message code means: its class, causes, fixes and page.

## Interchange with SymPy and FORM

- [`to_sympy`](to_sympy.md) — the expression as a SymPy expression.
- [`from_sympy`](from_sympy.md) — a SymPy expression (or a string SymPy can sympify) as a WolfSymb expression.
- [`to_form`](to_form.md) — a FORM program that defines `Local F = e;` and prints it.
- [`from_form`](from_form.md) — the expression in FORM output `F = expression;` (or a bare expression).

## Tutorial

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
