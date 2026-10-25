"""Reference sources: WolfSymb scripts (.ws)."""

from build_reference import entry

G = ["scripts"]

GUIDE = dict(
    name="scripts",
    title="Scripts (.ws): derivations in FacetIR syntax",
    summary="""
A WolfSymb script is a derivation written in the FacetIR Surface syntax, one statement per line, and run
with `wolfsymb run file.ws` (or `python -m wolfsymb file.ws`). Statements bind values (`name := expr`),
define functions (`f(x) := ...`), print narration (`"text"`) and results (bare expressions), and verify claims
(`check(lhs = rhs)`: the difference must simplify to zero, and a failure makes the run fail). The
vocabulary covers algebra, calculus (`integrate`, `dsolve`, `eulerLagrange`, `powerRecurrence`), metrics in
components (`metric`, `ricci`, `einstein`, `laplacian`, `geodesics`), abstract-index tensors (`indexSpace`,
`riemannTensor`, `nabla`, `tensorReduce`), noncommutative algebras (`algebra`, `comm`) and trigonometry.

Ten worked derivations in examples/physics:
01 Einstein's equations from the Einstein-Hilbert action (Jacobi's formula, the Palatini identity proved in
components, the variation in abstract indices, the contracted Bianchi identity, Gauss-Bonnet trivial in 4D);
02 Schwarzschild from the reduced action and from G_ab = 0; 03 Reissner-Nordström from the Einstein-Maxwell
equations; 04 Friedmann cosmology (equations, continuity, dust, radiation, de Sitter, the closed cycloid);
05 geodesics: perihelion precession (Mercury, 43″ per century), light bending (4M/b) and the ISCO at 6M;
06 hydrogen from the Schrödinger equation (separation, Frobenius recurrence, quantisation, Laguerre
functions, <r>, virial theorem); 07 hydrogen from so(4) (Runge-Lenz commutators as differential operators,
su(2)⊕su(2), Pauli's spectrum); 08 the harmonic oscillator (ladder algebra, position representation,
Hermite series); 09 angular momentum (su(2), spherical harmonics, Legendre polynomials); 10 Maxwell's
equations from the action (gauge invariance, charge conservation, waves, Poynting's theorem).
""",
    sections=[("Running scripts", ["run_script"]), ("Objects", ["class"])],
    tutorial="""
```
# kepler.ws
"Orbit equation u'' + u = M/l^2 (Newtonian):"
u0 := dsolve(diff[ph, ph](u(ph)) + u(ph) - M/l^2, u(ph))
u0
check(diff[ph, ph](u0) + u0 = M/l^2)
```

`wolfsymb run kepler.ws` prints the narration, the result and `✓ check(...)`, then `== kepler.ws: 1 checks passed`.

Syntax (FacetIR Surface, amended 24 October 2026):
- Juxtaposition multiplies: `2 x^2 - 3x`, `1/2 g t^2`, `(a + b)(c - d)`; `f(x)` is a call, `f (x)` a product.
- Prefix minus binds below `^`: `-x^2` is `-(x^2)`; after an operand `-` and `+` are binary.
- `e /. x -> 1`, `e /. list(x -> 1, A(r) -> 1 - 2 M/r)` substitute (a function rule replaces its derivatives
  too); `/.` binds tighter than `=`, `:=` and `|->`: `a := e /. x -> 1`, `check(e /. x -> 1 = 0)`.
  `e // f` applies f (loosest; `a := e // f` assigns the result).
- `u'(x)`, `u''(x)`, `diff[x : 2](f)`, `diff[x, y](f)`; `(x, y) |-> body`; `a, b := {1, 2}`. At a point,
  `u'(0)` and `g''(1)` are the derivatives there: `dsolve(diff[x, x](y(x)) + y(x) = 0, y(x), y(0) = 1, y'(0) = 2)`.
- `lieAlgebra({Lx, Ly, Lz}, (i, j) |-> bracket)` builds a Lie algebra from its brackets (indices from 0). For
  components with a `metric`: `lower(g, T)`, `raise(g, T, 0)` (index slots from 0, all by default),
  `mixed(g, T)`, and `changeCoordinates(g, {x -> r cos(t), y -> r sin(t)}, {r, t})` (also for expressions).
  `solve` handles polynomial systems, including solutions with multiplicity. `dsolve` knows Bessel and Airy
  equations and polynomial solutions (Legendre); `frobenius(eq, y(x), n)` gives series solutions about 0;
  `integrate` gives erf and Ei where they occur.
- Lists: `{1, 2, 3}` is `list(1, 2, 3)` (printed with braces); a set is `set(...)`. Names may use Greek and
  Latin letters: `θ`, `Γnew`, `é`; `π` is the constant (`2πr`), and `ℯ`, `∞`, `ⅈ`, `→`, `↦`, `≤`, `≥`, `≠` are
  read as `exp(1)`, `inf`, `I`, `->`, `|->`, `<=`, `>=`, `!=`.
- Einstein summation on component lists: `Fup[a, b] := gi[a, c] gi[b, d] F[c, d]`, `F2 := F[a, b] Fup[a, b]`,
  `check(E[i] B[i] = 0)`, `S[i] := epsilon(i, j, k) E[j] B[k]`. A repeated index that is not on the left is
  summed over each term containing it (sums, equation sides and list entries are separate scopes); the range is
  the length of the list it addresses or the arity of `epsilon`, or is declared: `E[i : 3] := F[i + 1, 0]`,
  `indexRange(3, i, j, k)`, or `indexRange(4)` as the default. Indices start at 0.
- Operators: `D := op(f |-> diff[x](f))`; `D^2 + X`, `D X` (composition), `comm(D, X)`, `apply(A, f)`, `D(f)`.
- Algebras: `algebra(list(gens), relations)` binds the generators; relations may be generated:
  `table[i : 0 .. 2](table[j : i + 1 .. 2](comm(G[i], G[j]) = I epsilon(i, j, k) G[k]))`.
- `check` prints ✓ when decided by a canonical form (rational functions, radicals, trigonometric identities) and
  ✓~ when only the simplify search found the zero. `wolfsymb run --md` writes a document, `--trace` timings.
- Identifiers have no underscores (FacetIR subscripts): built-ins are camel case (`eulerLagrange`, `ricciScalar`).
  Shadowing a built-in, a constant or a generator prints a warning. Decimal numbers are rejected (exactness).
- Definitions by cases: `f(0) := 1`, `f(n) := n f(n - 1)` (literal clauses first, results memoised);
  `f(x) := ...` and `f(x, y) := ...` coexist; guards `cond(f(x), x > 0) := ...`; patterns
  `f(?u + ?v I) := ...`, `g(?i, ?i, n) := ...` (a repeated variable means equal arguments, a plain name is a
  literal symbol there) and sequences `h(?x...) := total(list(x))`. A call no clause matches stays unevaluated.
- Names: values are immutable (`eq := x^2` then `x := 3` leaves eq alone). A bare name as a `diff`/`solve`/
  `coefficient` variable or on the left of a rule is the symbol even when it has a value (with a warning).
  Isolated definitions see only what they import, as a snapshot taken at definition:
  `T(v) := m v^2 / 2 @ uses(m)`, `F(x) := x^2 + c @ isolated` (c stays a symbol). An imported function brings
  the values it depends on, out of sight of the importer; `deps(f)` lists them. Assigning to a name that is a
  symbol in a stored value, or re-assigning a value a function reads when called, is reported;
  `wolfsymb run --names` prints every name, and `--strict` (or a first line `# strict`) turns these reports into
  errors and requires top-level definitions to declare `@ uses(...)` or `@ isolated`.
- Objects: `Pair := class("doc", fields(a, b := 1), require(b != 0, "msg"), ratio := a / b, scaled(k) := k ratio)`;
  `p := Pair(a := 3, b := 4)`, members `p::ratio`, `p::scaled(2)` (also `ratio(p)`, `scaled(p, 2)`), copies
  `p with (b := 5)`. Objects are immutable values; members are computed once, isolated like `@ uses`, and a
  copy keeps the cached members that read no changed field. `.` stays the dot product.
- Modules: `mech := module("mech.ws")` runs another script once, in its own interpreter, and gives its names as
  `mech::T(v)`; `import("mech.ws", T, E)` binds just those names. A module's other names never leak in, its
  checks must pass, and an exported function carries the values it depends on (as `@ uses`). `export(T, E)` in
  the module limits what it exports. Paths are relative to the importing file; circular imports are errors.
  Separate runs in one process share nothing but symbols.
- Dynamic scoping: `dynamicBlock(local(a := 7), body)` (Mathematica's `Block`, which the converter maps to it)
  rebinds the global `a` while the body runs, so functions that read `a` when called see 7; `block(local(...))`
  (`Module`) is lexical.
- Blocks and state: `block(local(t := 0), do[k : 1..n](t := t + k), t)`, `while(c, body)`,
  `setPart(m, i, j, v)` (Mathematica's `m[[i, j]] = v`), `clear(x)`, `previousResult` (Mathematica's `%`).

From Mathematica: `wolfsymb convert notebook.nb` (or `.m`, `.wl`) writes the script, reading the notebook as a
file without evaluating it; untranslated statements (graphics, numerics, external packages) are kept as
comments. `wolfsymb run --keep-going` continues past failing statements. `wolfsymb repl` is an interactive session
(statements continue while brackets are open, `:names`, `:help`, `:quit`). Syntax highlighting for VS Code:
tools/vscode-ws, generated by tools/make_vscode_grammar.py from the interpreter's vocabulary. `wolfsymb convert --isolate` also gives each
definition `@ uses(...)` (or `@ isolated`) where that keeps Mathematica's meaning: every name it reads, also
through the functions it calls, is defined before it and not changed afterwards, and it does not use `Block`.
The other definitions stay late-binding, with a comment saying why.
""",
)

ENTRIES = [
    entry("run_script", [("run_script(path)", "runs a .ws file and returns the interpreter (`passed`, `failed`, `env`)."),
                         ("wolfsymb.script.run_text(text)", "runs script text."),
                         ("wolfsymb run a.ws b.ws", "the command line: each file in its own process; the exit code is 1 when a check failed, 2 on an error.")],
          module="wolfsymb",
          details=["Statements: `\"text\"` (narration), `name := expr`, `f(x, y) := expr` (body evaluated at each call), "
                   "`expr` (printed), `check(lhs = rhs)` or `check(condition)`, `show(a, ...)`, `assume(r > 0)` (positive "
                   "symbols). A statement continues while brackets are open or the line ends with an operator or comma.",
                   "Values: expressions, lists (`list(a, b)`, nested lists as matrices), equations `a = b`, rules `a -> b`, "
                   "metrics, algebras (`algebra(list(gens), list(relations))` binds the generator names), tensor "
                   "heads and indices (`indices(L, a, b)` binds index names).",
                   "An unbound name is a symbol; an unbound name applied to arguments, `A(r)`, is an unknown function. "
                   "Function declarations live in the default context, so scripts run in one process share them.",
                   "Errors stop the run with the file name, line number and statement."],
          examples={"Basic examples": ["from wolfsymb.script import run_text\n"
                                       "it = run_text('f(x) := x^3\\ncheck(diff[x](f(x)) = 3*x^2)\\nintegrate[x : 0 .. 1](f(x))')"]},
          related=["integrate", "dsolve", "Metric", "euler_lagrange"], guides=G),
    entry("class", [('C := class("doc", fields(a, b := default), require(cond, "msg"), uses(g), m := body, '
                     'f(x) := body, alias(new, m[, deprecated]), show := text, call(x) := body)',
                     "a class of immutable objects (in scripts)."),
                    ("obj := C(a := v, ...)", "an object (named or positional field values)."),
                    ("obj::m, obj::f(x), m(obj), f(obj, x)", "members; the call forms work when no function m is defined."),
                    ("obj with (a := v, ...)", "a copy with fields replaced.")],
          module="wolfsymb (scripts)",
          details=["Members are properties (`m := body`, computed on first use and cached) or methods (`f(x) := body`, "
                   "memoised per argument values). A body sees the fields and members by name, `self`, the class itself, "
                   "its parameters, built-ins and the names imported with `uses(...)` or `m := body @ uses(g)` "
                   "(snapshots taken when the class is defined, as for isolated functions). Other script names are "
                   "symbols inside, with a warning.",
                   "Caches are exact: each member depends on the fields its body mentions, directly or through other "
                   "members (`self` counts as all fields). `obj with (...)` keeps every cached member that reads no "
                   "changed field. Objects of a class with equal fields are equal and share one memo; redefining the "
                   "class starts a new one. Fields are immutable: assigning one inside a body is an error.",
                   "`call(x) := ...` makes objects callable (`obj(x)`); a member may return another object "
                   "(`obj::sub::m`); `require` conditions are checked at construction; `alias(old, new, deprecated)` "
                   "keeps an old member name with a warning.",
                   "Introspection: `fields(obj)` (rules), `members(C)`, `cached(obj)`, `deps(obj::m)` (the fields m "
                   "reads), `help(C)`. `save(obj, \"file\")` writes the fields and cached members (JSON, expressions "
                   "as canonical CBOR); `load(\"file\")` needs the class defined under the same name and drops the caches "
                   "if its definition changed.",
                   "From Python: `obj.m`, `obj.f(x)`, `obj.with_(a=v)`, `C(v1, b=v2)`. A dataclass decorated with "
                   "`@wolfsymb.script_class` is constructible in scripts, `::` reads its fields and methods and `with` "
                   "uses dataclasses.replace.",
                   "Syntax: `::` binds like a call (`x sol::Omega^2` is `x ((sol::Omega)^2)`), `with` just above `:=`; "
                   "`.` stays the dot product."],
          examples={"Basic examples": [
              "from wolfsymb.script import run_text\n"
              "src = 'Pair := class(\"Two numbers.\", fields(a, b := 1), ratio := a / b, scaled(k) := k ratio)\\n'\n"
              "src += 'p := Pair(a := 3, b := 4)\\np::scaled(2)\\nq := p with (b := 5)\\nq::ratio\\n'\n"
              "it = run_text(src, echo=False)\n"
              "it.env['p'].scaled(2), it.env['q'].ratio, it.env['p'].cached_members()"]},
          related=["run_script"], guides=G),
]


# Script (.ws) examples for the names that scripts share with the Python functions.
WS_SCRIPTS = {
    'class': 'Pair := class("Two numbers.", fields(a, b := 1), ratio := a / b, scaled(k) := k ratio)\np := Pair(a := 3, b := 4)\np::scaled(2)\nq := p with (b := 2)\nq::ratio',
}
for _e in ENTRIES:
    if _e.name in WS_SCRIPTS:
        _e.examples.setdefault("Scripts", []).append("%ws\n" + WS_SCRIPTS[_e.name])


# One explicit call for every documented option (tests/unit/test_reference_examples_coverage.py).
OPTION_EXAMPLES = {
    'run_script': ["import io, os, tempfile\npath = os.path.join(tempfile.mkdtemp(), 'demo.ws')\nopen(path, 'w').write('2 + 3\\n')\nbuf = io.StringIO()\nrun_script(path, out=buf, echo=True)\nbuf.getvalue()", 'buf2 = io.StringIO()\nrun_script(path, out=buf2, echo=False)\nbuf2.getvalue()'],
}
for _e in ENTRIES:
    if _e.name in OPTION_EXAMPLES:
        _e.examples.setdefault("Options", []).extend(OPTION_EXAMPLES[_e.name])
