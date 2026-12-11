# jobs.events

> `events(job, since=-1, mode='milestones', max_events=40)`  
> the events after seq `since`: plan, progress, state, checkpoint, alert, statement_failed, resumed, done.

*Module:* `wolfsymb.jobs`

## Details

- mode 'stream' gives every event, 'milestones' all but progress, 'digest' one summary.
- At most `max_events` are returned; older ones are counted in `coalesced`, alerts are always kept.

## Examples

### Basic examples

```python
[e['type'] for e in jobs.events(job, mode='stream')['events']]
```
```text
= ['plan', 'progress', 'checkpoint', 'progress', 'checkpoint', 'done']
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `since` | int | `-1` |  |
| `mode` | str | `'milestones'` |  |
| `max_events` | int | `40` | At most ``max_events``: older ones are coalesced into a count, never silently dropped. |

## Related functions

[`jobs.status`](jobs.status.md)

## Guides

[Jobs, handles and derivation checks](guide-jobs.md)
