# class

> `C := class("doc", fields(a, b := default), require(cond, "msg"), uses(g), m := body, f(x) := body, alias(new, m[, deprecated]), show := text, call(x) := body)`  
> a class of immutable objects (in scripts).
>
> `obj := C(a := v, ...)`  
> an object (named or positional field values).
>
> `obj::m, obj::f(x), m(obj), f(obj, x)`  
> members; the call forms work when no function m is defined.
>
> `obj with (a := v, ...)`  
> a copy with fields replaced.

*Module:* `wolfsymb (scripts)`

## Details

- Members are properties (`m := body`, computed on first use and cached) or methods (`f(x) := body`, memoised per argument values). A body sees the fields and members by name, `self`, the class itself, its parameters, built-ins and the names imported with `uses(...)` or `m := body @ uses(g)` (snapshots taken when the class is defined, as for isolated functions). Other script names are symbols inside, with a warning.
- Caches are exact: each member depends on the fields its body mentions, directly or through other members (`self` counts as all fields). `obj with (...)` keeps every cached member that reads no changed field. Objects of a class with equal fields are equal and share one memo; redefining the class starts a new one. Fields are immutable: assigning one inside a body is an error.
- `call(x) := ...` makes objects callable (`obj(x)`); a member may return another object (`obj::sub::m`); `require` conditions are checked at construction; `alias(old, new, deprecated)` keeps an old member name with a warning.
- Introspection: `fields(obj)` (rules), `members(C)`, `cached(obj)`, `deps(obj::m)` (the fields m reads), `help(C)`. `save(obj, "file")` writes the fields and cached members (JSON, expressions as canonical CBOR); `load("file")` needs the class defined under the same name and drops the caches if its definition changed.
- From Python: `obj.m`, `obj.f(x)`, `obj.with_(a=v)`, `C(v1, b=v2)`. A dataclass decorated with `@wolfsymb.script_class` is constructible in scripts, `::` reads its fields and methods and `with` uses dataclasses.replace.
- Syntax: `::` binds like a call (`x sol::Omega^2` is `x ((sol::Omega)^2)`), `with` just above `:=`; `.` stays the dot product.

## Examples

### Basic examples

```python
from wolfsymb.script import run_text
src = 'Pair := class("Two numbers.", fields(a, b := 1), ratio := a / b, scaled(k) := k ratio)\n'
src += 'p := Pair(a := 3, b := 4)\np::scaled(2)\nq := p with (b := 5)\nq::ratio\n'
it = run_text(src, echo=False)
it.env['p'].scaled(2), it.env['q'].ratio, it.env['p'].cached_members()
```
```text
= (3/2, 3/5, ['ratio', 'scaled(2)'])
```

### Scripts

```ws
Pair := class("Two numbers.", fields(a, b := 1), ratio := a / b, scaled(k) := k ratio)
p := Pair(a := 3, b := 4)
p::scaled(2)
q := p with (b := 2)
q::ratio
```
```text
3/2
3/2
```

## Related functions

[`run_script`](run_script.md)

## Guides

[Scripts (.ws): derivations in FacetIR syntax](guide-scripts.md)
