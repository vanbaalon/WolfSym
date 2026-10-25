# memberQ

> `memberQ(list, x)`  
> true when x equals one of the elements of list.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `MemberQ[list, pattern]`. x is a pattern (see `cases`) or a value compared by equality with the top-level elements. A sum or product is searched as its list of terms or factors.

## Examples

### Basic examples

```ws
memberQ({1, 2, 3}, 2)
memberQ({1, 2, 3}, 5)
```
```text
true
false
```

### Scope

```ws
memberQ({{1, 2}}, {1, 2})
memberQ({{1, 2}}, 1)
memberQ(a + b, a)
memberQ({1, a}, cond(?n, integerQ(n)))
```
```text
true
false
true
true
```

### Properties and relations

```ws
memberQ({1, 2, 3}, 2) = (count({1, 2, 3}, 2) > 0)
```
```text
True = True
```

## Related functions

[`freeQ`](freeQ.md) · [`count`](count.md) · [`position`](position.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)
