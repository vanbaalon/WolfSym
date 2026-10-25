# apply

> `apply(A, f)`  
> the operator A (built with `op`, a sum, product or power of operators) applied to the function f.

*Module:* `wolfsymb.script`

## Details

- Not Mathematica's `Apply` (that is `applyList`). `apply(A, f)` applies a noncommutative-algebra operator made by `op(g |-> ...)` (or a combination `A + B`, `A B`, `A^2`, `comm(A, B)`) to an expression; if A is a user function it is simply called with f.

## Examples

### Basic examples

```ws
D := op(g |-> diff[x](g))
apply(D, x^3)
```
```text
3 * x^2
```

### Scope

```ws
D := op(g |-> diff[x](g))
X := op(g |-> x g)
apply(D^2, x^3)
apply(comm(D, X), x^3)
```
```text
6 * x
x^3
```

### Properties and relations

```ws
D := op(g |-> diff[x](g))
X := op(g |-> x g)
apply(comm(D, X), h(x)) = h(x)
```
```text
h(x) = h(x)
```

## Related functions

[`op`](op.md) · [`applyList`](applyList.md) · [`map`](map.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)
