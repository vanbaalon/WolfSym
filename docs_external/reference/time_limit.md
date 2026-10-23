# time_limit

> `with time_limit(seconds): ...`  
> kernel calls in the block raise `TimeBudgetExceeded` once `seconds` have passed.

*Module:* `wolfsymb`

## Details

- Cooperative: long kernel loops (term loops, series coefficients, Gröbner bases, linear solvers, MZV reduction, polylog sums, …) check the deadline between steps. A single FLINT call (one large product or factorisation) is not interrupted, so the overshoot is bounded by the longest such call.
- The deadline belongs to the calling thread. Nested limits can only shorten the outer one; on exit the outer deadline is restored.
- `interrupt_all` from another thread stops the block's operations (as it stops any running operation).
- `budget(seconds=s)` passed to an operation does the same for that call.
- Mathematica: `TimeConstrained[expr, t]` (which returns `$Aborted` instead of raising).

## Examples

### Basic examples

```python
with time_limit(1.0):
    r = expand((x + y + 1)**10)
term_count(r)
```
```text
= 66
```

```python
# raises
g = expand((x + y + z + 1)**60)
with time_limit(0.01):
    diff(g, x, 3)
```
```text
! TimeBudgetExceeded: time budget exceeded
```

### Applications

Try a cheap method under a deadline, fall back otherwise:


```python
def attempt(e, seconds):
    try:
        with time_limit(seconds):
            return diff(e, x, 3)
    except ws.errors.TimeBudgetExceeded:
        return None
attempt(g, 0.005) is None, attempt(x**5, 0.005)
```
```text
= (True, 60 * x^2)
```

## Algorithms and credits

- Deadlines are thread-local; kernel loops poll a steady clock and a global interrupt epoch between
  steps (no signals, no thread cancellation), so every exception leaves the kernel in a consistent state.

## Related functions

[`interrupt_all`](interrupt_all.md) · [`budget`](budget.md) · [`Budget`](Budget-class.md) · [`errors`](errors.md) · [`set_threads`](set_threads.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
