# save

> `save(obj, "file")`  
> writes an object's fields and cached members to a JSON file.

*Module:* `wolfsymb.script`

## Details

- Expressions are stored in canonical CBOR inside the JSON. Restore with `load`. Only script objects can be saved. The path is relative to the working directory.

## Examples

### Basic examples

```ws
Pair := class("Two numbers.", fields(a, b := 1), ratio := a / b, scaled(k) := k ratio)
p := Pair(a := 3, b := 4)
p::ratio
save(p, "p.json")
load("p.json")
```
```text
3/4
Pair(a: 3, b: 4)
```

### Without caches

```ws
Pair := class("Two numbers.", fields(a, b := 1), ratio := a / b, scaled(k) := k ratio)
save(Pair(a := 2, b := 5), "r.json")
cached(load("r.json"))
```
```text
{}
```

## Related functions

[`load`](load.md) · [`class`](class.md)

## Guides

[Scripts: the language](guide-script-language.md)
