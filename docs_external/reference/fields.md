# fields

> `fields(obj)`  
> the fields of the object as a list of rules a -> value.

*Module:* `wolfsymb.script`

## Details

- Also works for a Python dataclass registered with `@wolfsymb.script_class`.

## Examples

### Basic examples

```ws
Pair := class("Two numbers.", fields(a, b := 1), ratio := a / b, scaled(k) := k ratio)
p := Pair(a := 3, b := 4)
fields(p)
fields(Pair(7))
```
```text
{a -> 3, b -> 4}
{a -> 7, b -> 1}
```

### Defaults

```ws
Pair := class("Two numbers.", fields(a, b := 1), ratio := a / b, scaled(k) := k ratio)
p := Pair(a := 3)
fields(p)
fields(p with (b := 9))
```
```text
{a -> 3, b -> 1}
{a -> 3, b -> 9}
```

## Related functions

[`class`](class.md) · [`members`](members.md) · [`with`](with.md)

## Guides

[Scripts: the language](guide-script-language.md)
