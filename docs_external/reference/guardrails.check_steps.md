# guardrails.check_steps

> `check_steps(steps, method='auto', seconds=20.0)`  
> check a derivation one equality at a time; the first failing step with a witness and a hint at the hidden assumption.

*Module:* `wolfsymb.guardrails`

## Details

- `equal` is True only when certified, False only with an exact witness point, None when undecided.
- The hint names a symbol whose fixing at a small integer makes the step hold.
- method='tensor' compares declared tensor expressions with tensor_equal.

## Examples

### Basic examples

```python
check_steps(['(x + 1)^2', 'x^2 + 2*x + 1'])['ok']
```
```text
= True
```

```python
check_steps(['g*D*(D - 2)', 'g*D^2 - 2*g*D', '2*g*D - 4*g', '-2*g'])['first_failure']
```
```text
= {'from': 1, 'to': 2, 'equal': False, 'trust': 'certified', 'method': 'witness in the assumption domain', 'witness': {'D': '-5', 'g': '6'}, 'hint': 'the step holds only when D = 2'}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `method` | str | `'auto'` |  |
| `seconds` | float | `20.0` |  |

## Related functions

[`checkSteps`](checkSteps.md) · [`equivalent`](equivalent.md) · [`tensor_equal`](tensor_equal.md)

## Guides

[Jobs, handles and derivation checks](guide-jobs.md)
