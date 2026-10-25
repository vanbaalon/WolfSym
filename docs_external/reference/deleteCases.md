# deleteCases

> `deleteCases(list, pattern)`  
> the elements of list that do not match pattern.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `DeleteCases[list, pattern]` at level 1 only. The pattern language is that of `cases` (`?x`, `?_`, `cond(?n, test)`, literals by equality).

## Examples

### Basic examples

```ws
deleteCases({1, 2, 1, 3}, 1)
```
```text
{2, 3}
```

```ws
deleteCases({1, a, 2, b}, cond(?n, headQ(n, "Integer")))
```
```text
{a, b}
```

### Scope

```ws
deleteCases({f(1), g(2), f(3)}, f(?_))
```
```text
{g(2)}
```

### Properties and relations

```ws
L := {1, a, 2, f(x), 3}
join(cases(L, cond(?n, headQ(n, "Integer"))), deleteCases(L, cond(?n, headQ(n, "Integer"))))
```
```text
{1, 2, 3, a, f(x)}
```

## Related functions

[`cases`](cases.md) · [`delete`](delete.md) · [`select`](select.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)
