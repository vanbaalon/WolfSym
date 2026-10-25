# stringRiffle

> `stringRiffle(list)`  
> the elements of list joined with a space.
>
> `stringRiffle(list, sep)`  
> joined with the separator sep.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `StringRiffle[list, sep]` (no left/right delimiter form). Strings are used as they are and other elements are written as text.

## Examples

### Basic examples

```ws
stringRiffle({1, 2, 3}, ", ")
stringRiffle({a, b})
```
```text
1, 2, 3
a b
```

### Scope

```ws
stringRiffle({"a", "b", "c"}, "-")
```
```text
a-b-c
```

## Related functions

[`stringJoin`](stringJoin.md) · [`toString`](toString.md) · [`stringReplace`](stringReplace.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
