# subst

> `subst(e, x -> v, ...)`  
> e with the rules applied.
>
> `e @ subst(x -> v, ...)`  
> the same, written as an option.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `e /. rules`. Both forms substitute simultaneously. A function rule `A(r) -> 1 - 2 M/r` also replaces its derivatives. `@` is the loosest operator but scripts apply `subst` to the expression next to it: `x^2 + y @ subst(x -> 3)` is `y + 9`.
- A bare name on the left is the symbol even if it has a value (a warning is printed).

## Examples

### Basic examples

```ws
subst(x^2 + y, x -> 3)
subst(x^2 + y, x -> 3, y -> 1)
(x^2 + y) @ subst(x -> 3, y -> 1)
```
```text
y + 9
10
10
```

### Bound names

```ws
x := 5
x^2 @ subst(x -> 2)
```
```text
25
```

## Related functions

[`operators`](operators.md) · [`lam`](lam.md) · [`substitute`](substitute.md) · [`replace`](replace.md)

## Guides

[Scripts: the language](guide-script-language.md)
