# deps

> `deps(f)`  
> the names f imports and the names captured with them, as list(list(imports), captured).
>
> `deps(obj::m)`  
> the fields the member m reads.

*Module:* `wolfsymb.script`

## Details

- An isolated definition (`f(x) := body @ uses(m)` or `@ isolated`) sees only its parameters, the imported names, built-ins and itself; imports are snapshots taken at definition. `deps` lists the imports and the dependencies that came along with imported functions.
- A function without imports gives `{{}, {}}`.

## Examples

### Functions

```ws
m := 3
T(v) := m v^2 / 2 @ uses(m)
T(2)
m := 100
T(2)
deps(T)
```
```text
6
6
{{m}, {}}
```

```ws
F(x) := x^2 + c @ isolated
c := 5
F(2)
deps(F)
```
```text
c + 4
{{}, {}}
```

### Members

```ws
Pair := class("Two numbers.", fields(a, b := 1), ratio := a / b, scaled(k) := k ratio)
p := Pair(a := 3, b := 4)
deps(p::ratio)
```
```text
{a, b}
```

## Related functions

[`class`](class.md) · [`operators`](operators.md) · [`import`](import.md)

## Guides

[Scripts: the language](guide-script-language.md)
