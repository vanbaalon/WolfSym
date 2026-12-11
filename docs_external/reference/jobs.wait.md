# jobs.wait

> `wait(job, timeout=60.0, until=TERMINAL)`  
> wait until the job reaches a final state (or `until`).

*Module:* `wolfsymb.jobs`

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `timeout` | float | `60.0` | Wait (polling the state file) until the job reaches one of ``until`` or ``timeout`` seconds pass. |
| `until` |  | `"('succeeded', 'failed', 'cancelled', 'budget_exhausted')"` | Wait (polling the state file) until the job reaches one of ``until`` or ``timeout`` seconds pass. |

## Related functions

[`jobs.result`](jobs.result.md)

## Guides

[Jobs, handles and derivation checks](guide-jobs.md)
