# guardrails.lint

> `lint(script)`  
> likely mistakes in a script, without running it.

*Module:* `wolfsymb.guardrails`

## Details

- The static check's diagnostics (parse errors, W_SPELL) plus W_UNUSED, W_REDEFINED, W_NEAR_DUPLICATE, W_MIXED_DIMENSIONS and W_CONVENTION_UNSET.

## Examples

### Basic examples

```python
[d['code'] for d in lint('a := 1\na := 2\nprint(a)')['diagnostics']]
```
```text
= ['W_REDEFINED']
```

```python
[d['code'] for d in lint('alpha := 1\nalhpa := 2\nprint(alpha, alhpa)')['diagnostics']]
```
```text
= ['W_NEAR_DUPLICATE']
```

## Related functions

[`guardrails.check_steps`](guardrails.check_steps.md)

## Guides

[Jobs, handles and derivation checks](guide-jobs.md)
