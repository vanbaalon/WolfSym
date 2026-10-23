# interrupt_all

> `interrupt_all()`  
> makes every running kernel operation, in any thread, stop at its next check.

*Module:* `wolfsymb`

## Details

- Running operations raise `TimeBudgetExceeded("operation interrupted")`; operations started afterwards are not affected.
- Every kernel call that releases the Python GIL marks itself as an operation, so it observes the interrupt with or without a `time_limit`; checks sit between steps, so a single large FLINT call finishes first.
- Mathematica: `Abort[]`.

## Examples

### Basic examples

```python
import threading, time
g = expand((x + y + z + 1)**60)
result = []
def work():
    try:
        expand(g * (x - y + 1)**30)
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
