# interrupt_all

> `interrupt_all()`  
> makes every kernel operation running under a time limit, in any thread, stop at its next check.

*Module:* `wolfsymb`

## Details

- Running operations raise `TimeBudgetExceeded("operation interrupted")`; operations started afterwards are not affected.
- Only operations that run under `time_limit` (or with `budget(seconds=...)`) observe the interrupt. To make a long computation interruptible, wrap it in a generous `time_limit`.
- Mathematica: `Abort[]`.

## Examples

### Basic examples

```python
import threading, time
g = expand((x + y + z + 1)**60)
result = []
def work():
    try:
        with time_limit(60):
            diff(g, x, 3)
        result.append('finished')
    except ws.errors.TimeBudgetExceeded as err:
        result.append(str(err))
t = threading.Thread(target=work)
t.start(); time.sleep(0.05); interrupt_all(); t.join()
result
```
```text
= ['operation interrupted']
```

## Related functions

[`time_limit`](time_limit.md) · [`budget`](budget.md) · [`errors`](errors.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
