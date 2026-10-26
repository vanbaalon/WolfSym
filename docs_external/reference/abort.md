# abort

> `abort(controller=None)`  
> requests a stop of the scope of `controller`, or without one of the innermost running scope; True when a request was made.
>
> `AbortController()`  
> a one-shot, thread-safe handle; `.abort()` requests the stop, `.requested` tells whether it was requested.
>
> `with abort_scope(controller): ...`  
> runs the block so that `controller.abort()` (from any thread) stops it with `OperationAborted`.
>
> `check_abort()`  
> a cancellation checkpoint for Python code running inside a scope.

*Module:* `wolfsymb`

## Details

- Aborting unwinds the current calculation only: the kernel, immutable expressions, declarations and completed assignments stay usable, and the next calculation runs in the same context. It is not a process kill and not a pause: an aborted calculation cannot be resumed.
- The stop raises `OperationAborted` (`E_ABORTED`), which derives from `KeyboardInterrupt`, not from `Exception`, so ordinary `except Exception` fallbacks inside algorithms do not swallow it. Catch it at an evaluation boundary.
- A handle is one-shot: create a new `AbortController` for each calculation. A request made before the scope is entered is seen when it starts. Nested scopes inherit the outer cancellation and restore the previous scope on exit. Native parallel workers inherit the handle.
- `abort()` without a handle outside any scope returns False and never interrupts unrelated work (unlike the process-wide `interrupt_all()`). Deadlines are separate: `time_limit` and `Budget(seconds=...)` raise `TimeBudgetExceeded` (`E_BUDGET_TIME`).
- Cancellation is cooperative: a single FLINT/Arb call without checkpoints may finish before the stop is seen. Completed side effects (files, mutable containers) are not rolled back.
- `.ws` scripts use `abort()`; every `Interpreter.run` has its own scope, so the statements before `abort()` keep their bindings. In WFolio the Stop button of a persistent WolfSymb cell uses the same mechanism.
- See [abort and continuation](../abort-and-continue.md) for the C++ API, notebook controls and limits.

## Examples

### Basic examples

```python
ctl = AbortController()
ctl.abort()   # requested before the scope: seen when it starts
try:
    with abort_scope(ctl):
        expand((1 + symbol('x'))**200)
except errors.OperationAborted as err:
    result = err.code
result
```
```text
= E_ABORTED
```

```python
abort()   # no running scope: nothing to stop
```
```text
= False
```

### Scope

From another thread: the calculation stops at its next checkpoint.


```python
import threading, time
x, y = symbols('x y')
ctl = AbortController()
threading.Timer(0.05, ctl.abort).start()
try:
    with abort_scope(ctl):
        while True:
            check_abort()
            time.sleep(0.01)
except errors.OperationAborted:
    stopped = True
stopped, ctl.requested
```
```text
= (True, True)
```

The session continues with the same symbols:


```python
diff(x**3 * y, x)
```
```text
= 3 * x^2 * y
```

### Options

```python
ctl = AbortController()
try:
    with abort_scope(ctl):
        abort(controller=ctl)
except KeyboardInterrupt as err:
    outcome = type(err).__name__
(outcome, ctl.requested)
```
```text
= ('OperationAborted', True)
```

### Properties and relations

```python
issubclass(errors.OperationAborted, KeyboardInterrupt), issubclass(errors.OperationAborted, Exception)
```
```text
= (True, False)
```

### Scripts

```ws
help("abort")
```
```text
abort(controller=None)
    requests a stop of the scope of `controller`, or without one of the innermost running scope; True when a request was made.

AbortController()
    a one-shot, thread-safe handle; `.abort()` requests the stop, `.requested` tells whether it was requested.

with abort_scope(controller): ...
    runs the block so that `controller.abort()` (from any thread) stops it with `OperationAborted`.

check_abort()
    a cancellation checkpoint for Python code running inside a scope.

Options: controller=None

More: help('abort', full=True)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `controller` | AbortController \| None | `None` | the scope to stop; None stops the innermost running scope |

## Returns

`abort`: True when a stop was requested, False when there is no scope to stop. `abort_scope` yields its controller.

## Errors

- `E_ABORTED`: raised in the stopped calculation (an `OperationAborted`, a `KeyboardInterrupt`)

## Related functions

[`interrupt_all`](interrupt_all.md) · [`time_limit`](time_limit.md) · [`budget`](budget.md) · [`errors`](errors.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
