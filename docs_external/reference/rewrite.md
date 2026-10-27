# rewrite

> `rewrite(e, rule)`  
> e with the rule applied once, outermost first.
>
> `rewrite(e, {rule1, rule2, ...})`  
> the first rule that matches at a node fires; a replaced node is not searched again.

*Module:* `wolfsymb.rewrite`

## Details

- Mathematica: `ReplaceAll`. Sums and products are visited through their terms and factors (the `2*x` in `2*x + y` is a node), and rebuilt with the exact constructors, so the result is in canonical form. A rule `f(?x) -> rhs` evaluates `rhs` with the bindings of the first match; a rule `a -> b` between expressions replaces `a` literally. The engine is the C++ matcher of `wolfsymb.rewrite`; it agrees with `e /. rules` on the patterns of the script language.

## Examples

### Basic examples

```ws
rewrite(sin(x)^2 + sin(y)^2, sin(?t)^2 -> 1 - cos(t)^2)
```
```text
2 - cos(x)^2 - cos(y)^2
```

```ws
rewrite(f(a, b, c), f(?x, ?r...) -> g(r))
```
```text
g(b, c)
```

### Scope

```ws
rewrite(a + b + c, ?x + ?y -> w(x, y))
```
```text
w(a, b + c)
```

```ws
rewrite(f(1) + g(2), {f(?n) -> n, g(?n) -> 2 n})
```
```text
5
```

### Properties and relations

```ws
rewrite(sin(x)^2, sin(?t)^2 -> 1 - cos(t)^2) = sin(x)^2 /. (sin(?t)^2 -> 1 - cos(t)^2)
```
```text
1 - cos(x)^2 = 1 - cos(x)^2
```

### Possible issues

```ws
rewrite(f(x), f(?a) -> f(f(a)))
```
```text
f(f(x))
```

## Related functions

[`rewriteFixpoint`](rewriteFixpoint.md) · [`cases`](cases.md) · [`matchQ`](matchQ.md)

## Guides

[Rules and rewriting](guide-rewriting.md)
