# guardrails.handoff

> `handoff(job, format='json')`  
> the job's state for a new agent or a person; format 'ws' replays it as a script, 'md' a report.

*Module:* `wolfsymb.guardrails`

## Details

- json: state, named values with handles, failures, open questions, the next call.

## Examples

### Basic examples

```python
h = handoff(job)
h['state'], sorted(h['named'])
```
```text
= ('succeeded', ['r', 's'])
```

```python
print(handoff(job, format='ws').split('\n', 2)[2])
```
```text
r := expand((a + b)^4)
# = a^4 + 4*a^3*b + 6*a^2*b^2 + 4*a*b^3 + b^4  [ex:6c113f1ddcb06ebe]  (exact)
s := factor(r)
# = (a + b)^4  [ex:a529dd162c963256]  (exact)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `format` | str | `'json'` |  |

## Related functions

[`jobs.result`](jobs.result.md)

## Guides

[Jobs, handles and derivation checks](guide-jobs.md)
