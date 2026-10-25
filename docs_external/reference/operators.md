# operators

> `name := expr`  
> binds a value (immutable; a rebinding replaces the name).
>
> `f(x, y) := body`  
> defines a function; `f(0) := 1` adds a clause for literal arguments, `f(?u) := ...` a pattern clause.
>
> `a, b := list`  
> destructuring: binds a and b to the elements of a list.
>
> `lhs = rhs`  
> an equation (a value that can be solved for or checked); in a condition it is decided by simplification.
>
> `x -> v, list(x -> 1, y -> 2)`  
> rules; a bare name on the left is the symbol.
>
> `e /. rules`  
> replaces everything matching the rules (Mathematica `ReplaceAll`).
>
> `!c`  
> not c: `!a && b` is `not(a) && b`, `!a = b` is `not(a = b)`.
>
> `e // f, e // f(a)`  
> postfix application: `f(e)`, `f(e, a)`.
>
> `a && b, a || b`  
> logic, short-circuit when decided; `eq1 && eq2` collects equations into a system.
>
> `a < b, a > b, a <= b, a >= b, a != b`  
> comparisons: true or false when decided, else an unevaluated predicate.
>
> `obj::m, obj::f(x)`  
> a member of an object or module (see class, module).
>
> `e @ subst(x -> v), f(x) := body @ uses(g)`  
> options: attributes after `@`, the loosest operator.
>
> `?x, ?x...`  
> pattern variables in definitions and rules: one argument, and a sequence.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `:=` is `=` (values here are computed once, on assignment), `=` is `==`, `/.` is `ReplaceAll`, `->` is `Rule`, `//` is the postfix `//`, `?x` is `x_`, `?x...` is `x___`.
- Precedence: `/.` binds tighter than `=`, `:=` and `|->`, so `a := e /. x -> 1` assigns the substituted value and `check(e /. x -> 1 = 0)` compares after substituting. `//` is the loosest apart from `@`: `a := e // f` assigns `f(e)`. `::` binds like a call.
- Prefix `!` is `not`: it binds tighter than `&&` and looser than `=`, so `!a && b` is `not(a) && b` and `!a = b` is `not(a = b)`. Equations written with `=` are values: `x^2 = 4` stays an equation, `solve(x^2 = 4, x)` solves it.
- A bare name as the left side of a rule, or as a `diff`/`solve`/`coefficient` variable, is the symbol even when it has a value (a warning is printed). A rule list can be written `{x -> 1, y -> 2}`.
- Definitions: literal clauses are tried first and results are memoised; `f(x)` and `f(x, y)` coexist; a call that no clause matches stays unevaluated. Repeated pattern variables `g(?i, ?i)` require equal arguments, and `h(?x...)` collects a sequence.
- Comparisons of symbolic quantities stay as predicates (`x < y`); inside `if`, `while` and `&&` a predicate that cannot be decided is an error or a `piecewise` (see `if`).

## Examples

### Basic examples

```ws
e := a x^2 + b
e /. x -> 2
e /. {a -> 1, b -> 2}
(x + 1)^2 // expand
t := (x + 1)^2 // expand
t
```
```text
4 * a + b
x^2 + 2
x^2 + 2 * x + 1
x^2 + 2 * x + 1
```

```ws
sq(x) := x^2
sq(5)
g(0) := 1
g(n) := n g(n - 1)
g(4)
a, b := {1, 2}
a + b
```
```text
25
24
3
```

### Options

```ws
(x^2 + y) @ subst(x -> 3, y -> 1)
x^2 + y @ subst(x -> 3)
m := 3
T(v) := m v^2 / 2 @ uses(m)
m := 100
T(2)
```
```text
10
y + 9
6
```

### Equations and rules

```ws
x^2 = 4
solve(x^2 = 4, x)
solve(x - 4 = 0 && y - x = 1, {x, y})
r := x -> 2
r
```
```text
x^2 = 4
{{x -> 2}, {x -> -2}}
{{x -> 4, y -> 5}}
x -> 2
```

### Logic and comparison

```ws
1 < 2 && 2 < 3
1 < 2 || foo
not(1 < 2)
!(1 < 2)
!(2 = 3) && 1 < 2
2 >= 3
2 != 3
x < y
```
```text
true
true
false
false
true
false
true
x < y
```

### Patterns

```ws
f(?u) := u^2
f(3)
h(?x...) := total(list(x))
h(1, 2, 3)
```
```text
9
6
```

## Related functions

[`subst`](subst.md) · [`lam`](lam.md) · [`cond`](cond.md) · [`solve`](solve.md) · [`class`](class.md) · [`module`](module.md) · [`replace`](replace.md) · [`simplify`](simplify.md)

## Guides

[Scripts: the language](guide-script-language.md)
