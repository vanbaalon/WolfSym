# replaceRepeated

> `replaceRepeated(expr, rules, limit)`  
> applies replacements until structurally unchanged; default limit is 65536.

*Module:* `wolfsymb.script`

## Details

- The optional limit is an integer from 0 to 1000000. Exhaustion raises E_REPLACE_LIMIT instead of returning an unfinished answer.
- Plain-rule cycles are diagnosed early; pattern/delayed rules use the iteration budget because external state may change.
- Lists of rule lists are independent fixed-point calculations. Native -> rules retain their existing delayed pattern semantics.
- Converted Rule and RuleDelayed use dedicated compatibility forms; Mathematica MaxIterations is translated to limit.

## Examples

### Basic examples

```ws
replaceRepeated(x, {x -> y, y -> z}, 10)
```
```text
z
```

## Errors

- `E_REPLACE_LIMIT`: cycle or exhausted iteration limit
- `E_MMA_COMPAT`: invalid replacement contract

## Related functions

[`convert_report`](convert_report.md) · [`mathematicaCompatibility`](mathematicaCompatibility.md)

## Guides

[Mathematica compatibility](guide-mathematica-compatibility.md)
