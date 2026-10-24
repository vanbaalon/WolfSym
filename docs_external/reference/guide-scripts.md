# Scripts (.ws): derivations in FacetIR syntax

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

## Running scripts

- [`run_script`](run_script.md) — runs a .ws file and returns the interpreter (`passed`, `failed`, `env`).

## Objects

- [`class`](class.md) — a class of immutable objects (in scripts).

## Tutorial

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
