# with

> `obj with (a := v, ...)`  
> a copy of the object with fields replaced.

*Module:* `wolfsymb.script`

## Details

- Objects are immutable; `with` makes a new object and keeps every cached member that reads no changed field. It also works on a Python dataclass (via `dataclasses.replace`). Mathematica's `With` (constants substituted in a body) is `e @ subst(...)` here.
- `with` binds just above `:=`.

## Examples

### Basic examples

```ws
Pair := class("Two numbers.", fields(a, b := 1), ratio := a / b, scaled(k) := k ratio)
p := Pair(a := 3, b := 4)
q := p with (b := 5)
q::ratio
p::ratio
```
```text
3/5
3/4
```

### Caches are kept

```ws
Sq := class("Squares.", fields(a, b), sa := a^2, sb := b^2)
p := Sq(a := 3, b := 4)
p::sa
p::sb
cached(p)
cached(p with (a := 6))
cached(p with (b := 2))
```
```text
9
16
{sa, sb}
{sb}
{sa}
```

## Related functions

[`class`](class.md) · [`cached`](cached.md) · [`fields`](fields.md)

## Guides

[Scripts: the language](guide-script-language.md)
