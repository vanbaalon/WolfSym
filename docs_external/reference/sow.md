# sow

> `sow(x)`  
> records x in the innermost enclosing `reap` and returns x.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Sow[x]` with `Reap[expr]`. `reap(expr)` returns `{value, {{x1, x2, ...}}}` where the inner list holds the values sown while the expression was evaluated, or `{value, {}}` if nothing was sown. Tags (`Sow[x, tag]`) are not supported, so there is a single list of sown values. Outside `reap`, `sow(x)` just returns x.

## Examples

### Basic examples

```ws
reap(sow(a))
reap(map(sow, {1, 2, 3}))
```
```text
{a, {{a}}}
{{1, 2, 3}, {{1, 2, 3}}}
```

### Scope

```ws
reap(1 + 1)
reap(map(x |-> sow(x^2), range(4)))
```
```text
{2, {}}
{{1, 4, 9, 16}, {{1, 4, 9, 16}}}
```

### Properties and relations

```ws
sow(5)
last(reap(map(sow, {a, b})))
```
```text
5
{{a, b}}
```

## Related functions

[`map`](map.md) · [`select`](select.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)
