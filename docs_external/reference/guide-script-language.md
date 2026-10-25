# Scripts: the language

The forms of the .ws script language, one page each. A form is an ordinary call in the FacetIR Surface
syntax whose arguments are not all evaluated first: binders (`table[k : 1 .. 4](k^2)`), definitions
(`f(x) := ...`), scopes (`block`, `dynamicBlock`, `module`) or output (`print`). Indices written `v[i]` start at 0;
the list functions called as `part(...)`, `setPart(...)` count from 1, as Mathematica does.
Names are immutable values: assigning `x := 3` never changes an expression that already contains the symbol x.
Binder variables (`k` in `table[k : ...]`, `x` in `lim[x -> a]`) are always local symbols, even when the name has a value.

## Definitions and operators

- [`operators`](operators.md) — binds a value (immutable; a rebinding replaces the name).
- [`assume`](assume.md) — makes the names positive symbols for the rest of the script.
- [`assuming`](assuming.md) — the value of body, simplified once more with the conditions' names positive when body ends in `simplify(...)`.
- [`setCase`](setCase.md) — defines f at the evaluated arguments (a, b) to be value.
- [`setPart`](setPart.md) — m with part i replaced by v, assigned back to m.
- [`clear`](clear.md) — the names lose their values and definitions and are plain symbols again.
- [`deps`](deps.md) — the names f imports and the names captured with them, as list(list(imports), captured).
- [`lam`](lam.md) — an anonymous function of one variable.
- [`subst`](subst.md) — e with the rules applied.

## Control flow

- [`if`](if.md) — a when the condition c is true, b when false.
- [`cond`](cond.md) — a definition of f that applies only when the guard holds.
- [`do`](do.md) — evaluates body for k = a, ..., b.
- [`while`](while.md) — evaluates body repeatedly while c is true.
- [`void`](void.md) — evaluates the arguments in order and returns nothing.

## Sums, products, tables and limits

- [`table`](table.md) — the list of e for k = a, a+1, ..., b.
- [`sum`](sum.md) — the sum of e for k = a, ..., b.
- [`product`](product.md) — the product of e for k = a, ..., b.
- [`lim`](lim.md) — the limit of e as x approaches a (a may be inf).
- [`reap`](reap.md) — list(value of e, list(list(sown values))), the values passed to sow(x) while e ran.
- [`fderiv`](fderiv.md) — the derivative of u of orders k1, k2, ... at the point (a1, a2, ...).

## Scoping and modules

- [`block`](block.md) — evaluates the statements in a new local scope; the value of the last.
- [`local`](local.md) — declares names local to the enclosing block, optionally with initial values.
- [`dynamicBlock`](dynamicBlock.md) — evaluates the body with the globals x, y temporarily given the values, restoring them afterwards.
- [`with`](with.md) — a copy of the object with fields replaced.
- [`module`](module.md) — runs another script and returns its exports as a namespace.
- [`import`](import.md) — binds the names T and E from the module here.
- [`export`](export.md) — in a module file, the names it exports when imported.
- [`load`](load.md) — restores an object saved with save.

## Objects

- [`cached`](cached.md) — the list of members of the object that have been computed.
- [`fields`](fields.md) — the fields of the object as a list of rules a -> value.
- [`members`](members.md) — the members (properties and methods) of a class, an object's class or a module.
- [`save`](save.md) — writes an object's fields and cached members to a JSON file.
- [`get`](get.md) — the value stored under the key k in a table of coefficients.
- [`at`](at.md) — element i of a list (indices from 0).

## Output

- [`print`](print.md) — prints the values, one per line, indented.
- [`show`](show.md) — prints the values, one per line, indented.

## Algebras and indices

- [`lieAlgebra`](lieAlgebra.md) — the universal enveloping algebra (PBW order) of the Lie algebra with [g_i, g_j] = bracket(i, j).
- [`indices`](indices.md) — binds the names to index labels of the index space L.
- [`indexRange`](indexRange.md) — the named indices run over 0 .. n-1 in Einstein sums.
