# load

> `load("file")`  
> restores an object saved with save.

*Module:* `wolfsymb.script`

## Details

- The class must be defined under the same name; cached members are restored too, and are recomputed (with a warning) if the class definition changed since. The path is relative to the working directory.

## Examples

### Basic examples

```ws
Pair := class("Two numbers.", fields(a, b := 1), ratio := a / b, scaled(k) := k ratio)
p := Pair(a := 3, b := 4)
p::ratio
save(p, "p.json")
r := load("p.json")
cached(r)
r = p
```
```text
3/4
{ratio}
Pair(a: 3, b: 4) = Pair(a: 3, b: 4)
```

### Fields

```ws
Pair := class("Two numbers.", fields(a, b := 1), ratio := a / b, scaled(k) := k ratio)
save(Pair(a := 1, b := 8), "q.json")
fields(load("q.json"))
```
```text
{a -> 1, b -> 8}
```

## Related functions

[`save`](save.md) · [`class`](class.md) · [`cached`](cached.md)

## Guides

[Scripts: the language](guide-script-language.md)
