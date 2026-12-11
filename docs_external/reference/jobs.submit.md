# jobs.submit

> `submit(script=None, op=None, args=(), budget=None, on_budget='pause', idempotency_key=None, report='milestones', confirm=False, confirm_over_seconds=14400, stall_seconds=None, strict=False, name=None)`  
> start a job in a detached worker; returns {'job': 'job:N', 'state': 'queued', ...} at once.

*Module:* `wolfsymb.jobs`

## Details

- `budget` = {'seconds': s, 'memory': '8GB'}; `on_budget` 'pause' or 'fail'.
- The same `idempotency_key` returns the existing job (`existing: True`).
- A budget above `confirm_over_seconds` (4 hours) raises E_CONFIRMATION_REQUIRED with the estimate unless `confirm=True`.
- `op` and `args` (texts) submit one call: submit(op='factor', args=['x^2 - 1']).

## Examples

### Basic examples

```python
j['state'], j['statements']
```
```text
= ('queued', 2)
```

```python
st['state'], st['done']
```
```text
= ('succeeded', 2)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `script` | str \| None | `None` | ``script`` is WolfSymb script text, or give ``op`` and ``args`` (texts) for one call. |
| `op` | str \| None | `None` | ``script`` is WolfSymb script text, or give ``op`` and ``args`` (texts) for one call. |
| `args` |  | `'()'` | ``script`` is WolfSymb script text, or give ``op`` and ``args`` (texts) for one call. |
| `budget` | dict \| None | `None` | ``budget`` = {"seconds": s, "memory": "8GB"}; ``on_budget`` is "pause" (wait for extend_budget/resume) or "fail". |
| `on_budget` | str | `'pause'` | ``budget`` = {"seconds": s, "memory": "8GB"}; ``on_budget`` is "pause" (wait for extend_budget/resume) or "fail". |
| `idempotency_key` | str \| None | `None` | The same ``idempotency_key`` returns the existing job. |
| `report` | str | `'milestones'` | ``report`` is recorded as the job's preferred events mode. |
| `confirm` | bool | `False` | A budget above ``confirm_over_seconds`` needs ``confirm=True`` (E_CONFIRMATION_REQUIRED with the estimate). ``report`` is recorded as the job's preferred events mode. |
| `confirm_over_seconds` | float | `14400` | A budget above ``confirm_over_seconds`` needs ``confirm=True`` (E_CONFIRMATION_REQUIRED with the estimate). ``report`` is recorded as the job's preferred events mode. |
| `stall_seconds` | float \| None | `None` | ``stall_seconds`` sets when a running statement raises the stall alert (default: three times its slowest earlier run plus 5 s, else 300 s). |
| `strict` | bool | `False` | ``strict`` runs the script in strict mode. |
| `name` | str \| None | `None` | ``name`` labels the job in list_jobs and handoff (the file name from the CLI). |

## Errors

- `E_CONFIRMATION_REQUIRED`: a budget above the policy limit without confirm=True
- `E_USAGE`: neither or both of script and op

## Related functions

[`jobs.status`](jobs.status.md) · [`jobs.result`](jobs.result.md) · [`jobs.estimate`](jobs.estimate.md)

## Guides

[Jobs, handles and derivation checks](guide-jobs.md)
