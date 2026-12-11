# jobs.estimate

> `estimate(script)`  
> predicted time per statement and in total as ranges, with a quality (calibrated, rough or unknown) and risk flags.

*Module:* `wolfsymb.jobs`

## Details

- Calibrated: from earlier runs of the same statement with the same engine version.
- Rough: from sizes where a formula is known (the terms of an expanded power of a sum).

## Examples

### Basic examples

```python
e = jobs.estimate('expand((x + y + z)^30)')
e['statements'][0]['quality'], e['statements'][0]['terms']
```
```text
= ('rough', 496)
```

```python
jobs.estimate('r := expand((a + b)^4)')['quality']
```
```text
= calibrated
```

## Guides

[Jobs, handles and derivation checks](guide-jobs.md)
