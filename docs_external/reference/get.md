# get

> `get(d, k)`  
> the value stored under the key k in a table of coefficients.

*Module:* `wolfsymb.script`

## Details

- `powerRecurrence(eq, y(x))` returns such a table keyed by the shift of the power (e.g. -2, 0). Mathematica: `Lookup` / `assoc[key]`. A missing key is an error.

## Examples

### Basic examples

```ws
eq := diff[x, x](y(x)) + y(x) = 0
rec := powerRecurrence(eq, y(x))
rec
get(rec, 0)
get(rec, -2)
```
```text
{-2: m * (m - 1), 0: 1}
1
m * (m - 1)
```

### Use in a derivation

```ws
eq := diff[x, x](y(x)) - x y(x) = 0
rec := powerRecurrence(eq, y(x))
solve(get(rec, -2) = 0, m)
```
```text
{{m -> 1}, {m -> 0}}
```

## Related functions

[`power_recurrence`](power_recurrence.md) · [`solve`](solve.md)

## Guides

[Scripts: the language](guide-script-language.md)
