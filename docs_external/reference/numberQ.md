# numberQ

> `numberQ(e)`  
> true when e is an exact number or a numerical enclosure.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `NumberQ[e]`. True for integers, rationals, Gaussian numbers and the balls produced by `N`; false for symbols and for constants such as `pi` or `sqrt(2)` that are exact but not numbers (`numberQ(N(pi))` is true, `numberQ(pi)` false). Gaussian numbers count (`numberQ(2 + 3 I)`).

## Examples

### Basic examples

```ws
numberQ(3)
numberQ(1/2)
numberQ(x)
```
```text
true
true
false
```

### Scope

```ws
numberQ(N(pi))
numberQ(pi)
numberQ(2 + 3 I)
```
```text
true
false
true
```

### Properties and relations

```ws
select({1, x, 1/2, N(pi), pi}, numberQ)
```
```text
{1, 1/2, 3.1415926535897932385}
```

## Related functions

[`integerQ`](integerQ.md) · [`N`](N.md) · [`listQ`](listQ.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
