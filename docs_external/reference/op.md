# op

> `op(f)`  
> the operator g -> f(g) from a function f (a pure function or a name), usable in sums, products and powers.

*Module:* `wolfsymb.script`

## Details

- Builds a linear operator object for the noncommutative-algebra tools, e.g. `D := op(g |-> diff[x](g))`. Operators combine with `+`, `*` (composition) and `^` (iterated composition), `comm` and `anticomm`, and are evaluated with `apply(A, expr)`. An operator passed to `op` is returned unchanged; anything else that is not a function is an error.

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
apply(X D, x^2)
apply(D X, x^2)
```
```text
2 * x^2
3 * x^2
```

### Properties and relations

```ws
D := op(g |-> diff[x](g))
X := op(g |-> x g)
apply(D X - X D, sin(x)) = sin(x)
```
```text
sin(x) = sin(x)
```

## Related functions

[`apply`](apply.md) · [`map`](map.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)
