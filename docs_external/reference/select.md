# select

> `select(list, crit)`  
> the elements e of list with crit(e) true, in order.
>
> `select(list, crit, n)`  
> the first n such elements.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Select[list, crit]` and `Select[list, crit, n]`. `crit` is a predicate name (`evenQ`, `oddQ`, a user function) or a pure function returning true or false; a comparison in a pure function body needs parentheses, `x |-> (x > 2)`.
- The first argument must be a list (or a sum or product, read as its terms); `select(3, evenQ)` is an error.

## Examples

### Basic examples

```ws
select({1, 2, 3, 4, 5, 6}, evenQ)
```
```text
{2, 4, 6}
```

```ws
select({1, 2, 3, 4, 5}, x |-> (x > 2))
```
```text
{3, 4, 5}
```

### Scope

```ws
select({1, 2, 3, 4, 5, 6, 7, 8}, x |-> (mod(x, 3) = 0))
select({1, 2, 3, 4, 5}, x |-> (x > 1), 2)
```
```text
{3, 6}
{2, 3}
```

```ws
small(x) := x < 3
select({5, 1, 4, 2}, small)
select({a, 1, b, 2}, x |-> headQ(x, "Symbol"))
```
```text
{1, 2}
{a, b}
```

### Properties and relations

```ws
select({1, 2, 3, 4}, x |-> (x > 5))
length(select(range(100), oddQ))
```
```text
{}
50
```

## Related functions

[`cases`](cases.md) · [`deleteCases`](deleteCases.md) · [`count`](count.md) · [`position`](position.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)
