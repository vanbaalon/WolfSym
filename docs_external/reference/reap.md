# reap

> `reap(e)`  
> list(value of e, list(list(sown values))), the values passed to sow(x) while e ran.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Reap[e]` with `Sow`. Nested reaps collect separately; the list of sown values is `{}` when nothing was sown. A `Null` value is returned for an expression with no value.

## Examples

### Basic examples

```ws
reap(sow(1) + sow(2))
reap(4)
```
```text
{3, {{1, 2}}}
{4, {}}
```

### In a loop

```ws
reap(table[k : 1 .. 4](if(k = 2, sow(k^2), k)))
```
```text
{{1, 4, 3, 4}, {{4}}}
```

## Related functions

[`table`](table.md) · [`do`](do.md)

## Guides

[Scripts: the language](guide-script-language.md)
