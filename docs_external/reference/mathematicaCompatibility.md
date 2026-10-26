# mathematicaCompatibility

> `mmaRule(lhs, rhs)`  
> creates an immediate converted rule.
>
> `mmaRuleDelayed(lhs, rhs)`  
> creates a converted rule with a delayed RHS.
>
> `mmaReplaceAll(expr, rules)`  
> performs one replacement pass.
>
> `mmaUnsupported(operation, detail)`  
> raises E_MMA_COMPAT before evaluating unsupported source syntax.

*Module:* `wolfsymb.script`

## Details

- These are converter implementation forms, not a complete Wolfram evaluation engine.
- mmaRe/mmaIm/mmaConjugate retain general complex semantics independently of the native script real-variable convention.
- withDomain(conditions, body) checks and retains source exclusions before evaluation. Unknown exclusions appear in bridge metadata and W_REGION messages; false exclusions reject the request.
- Pattern variables shadow enclosing values. Immediate RHS values freeze when a rule is made; delayed RHS values are evaluated per match.
- Unsupported immediate RHS value types are rejected. General Hold attributes and package loading remain unsupported.

## Examples

### Basic examples

```ws
a := 2
r := mmaRule(f(?x), a*x)
a := 3
mmaReplaceAll(f(4), r)
```
```text
8
```

```ws
r := mmaRuleDelayed(f(?x), a*x)
a := 4
mmaReplaceAll(f(4), r)
```
```text
16
```

## Errors

- `E_MMA_COMPAT`: unsupported conversion or rule value type

## Related functions

[`convert_report`](convert_report.md) · [`replaceRepeated`](replaceRepeated.md)

## Guides

[Mathematica compatibility](guide-mathematica-compatibility.md)
