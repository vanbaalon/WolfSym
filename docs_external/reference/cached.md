# cached

> `cached(obj)`  
> the list of members of the object that have been computed.

*Module:* `wolfsymb.script`

## Details

- Properties are computed on first use and cached for the object's life; methods are memoised per arguments. `cached` shows which were computed; after `with`, caches of members unaffected by the change carry over.

## Examples

### Basic examples

```ws
Pair := class("Two numbers.", fields(a, b := 1), ratio := a / b, scaled(k) := k ratio)
p := Pair(a := 3, b := 4)
cached(p)
p::ratio
cached(p)
```
```text
{}
3/4
{ratio}
```

### After with

```ws
Sq := class("Squares.", fields(a, b), sa := a^2, sb := b^2)
p := Sq(a := 3, b := 4)
p::sa
p::sb
cached(p with (b := 5))
```
```text
9
16
{sa}
```

## Related functions

[`class`](class.md) · [`with`](with.md) · [`fields`](fields.md)

## Guides

[Scripts: the language](guide-script-language.md)
