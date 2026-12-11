# checkSteps

> `checkSteps(list(step1, step2, ...))`  
> True when every step follows from the previous one (certified).

*Module:* `wolfsymb.script`

## Details

- The script form of `guardrails.check_steps` (only the verdict).

## Examples

### Basic examples

```ws
checkSteps(list((x + 1)^2, x^2 + 2*x + 1))
```
```text
true
```

```ws
checkSteps(list(2*g*D - 4*g, -2*g))
```
```text
false
```

## Related functions

[`guardrails.check_steps`](guardrails.check_steps.md)

## Guides

[Jobs, handles and derivation checks](guide-jobs.md)
