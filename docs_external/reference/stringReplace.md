# stringReplace

> `stringReplace(s, "a" -> "b")`  
> s with every occurrence of the text a replaced by b.
>
> `stringReplace(s, {r1, r2, ...})`  
> the rules applied one after another.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `StringReplace[s, rules]`. Plain substring replacement, not patterns, and the rules are applied in sequence (a later rule sees the output of an earlier one), unlike Mathematica's simultaneous replacement.

## Examples

### Basic examples

```ws
stringReplace("hello world", "o" -> "0")
```
```text
hell0 w0rld
```

### Scope

```ws
stringReplace("hello world", {"o" -> "0", "l" -> "L"})
```
```text
heLL0 w0rLd
```

## Related functions

[`stringJoin`](stringJoin.md) · [`stringRiffle`](stringRiffle.md) · [`toString`](toString.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
