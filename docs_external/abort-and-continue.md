# Abort a calculation and keep its context

WolfSymb has a targeted cooperative abort API in both C++ and Python, and an `abort()` script command. Aborting unwinds the current evaluation and retains the kernel, immutable expressions, declared symbols and completed script bindings. The next calculation uses the same context. This is different from a process kill and from resuming an unfinished native stack.

## Notebook use

In WFolio, **Stop** on a persistent WolfSymb Scratch cell requests a preserving abort over a private control channel. The worker acknowledges and raises `OperationAborted` at a cancellation checkpoint. The attempt is recorded as cancelled with `session_preserved=true`; the worker PID and session ID remain the same. Existing outputs remain readable. A later evaluation can use earlier variables and functions.

A pending abort offers **Force stop**. Force stop terminates the process group and loses live session state. Ordinary Workbench runs are isolated one-shot processes; Python cells retain their existing process-stop semantics. Hard resource enforcement, process crashes and service shutdown can still discard a session. Do not describe abort as protection from crashes or memory exhaustion.

## Script command

```text
kept := 7
before := 11
abort()
kept := 999
```

The last assignment is not executed. In the same interpreter a later `result := kept + before` gives 18. Every `Interpreter.run` creates a fresh abort scope, so this also works outside a notebook. `keep_going=True` does not swallow abort.

Completed assignments and side effects are retained. The assignment whose right hand side is interrupted is not committed, but mutable containers, files, external processes or callbacks are not transactionally rolled back. No unfinished result is exported as a successful notebook artifact.

## Python API

```python
import wolfsymb as w

handle = w.AbortController()
try:
    with w.abort_scope(handle):
        result = w.expand((1 + x + y + z)**80 * (1 + x - y)**50)
except w.errors.OperationAborted:
    pass

# From a different control/UI thread while the scope is executing:
# handle.abort()                 # or w.abort(handle)
# Existing expressions and declarations are still usable after the scope ends.
next_result = w.diff(x**3, x)
```

A handle is one-shot. It is never reset while a worker could still hold it. Use a new handle for the next request. A request sent before a calculation enters its scope is observed when it begins; the same aborted handle cannot be reused to run another calculation. Nested scopes inherit outer cancellation and restore the previous scope on exit. `check_abort()` is a checkpoint for Python algorithms. `abort()` without a handle aborts the current innermost scope; outside a scope it returns False and never interrupts unrelated work.

`OperationAborted` has code `E_ABORTED` and derives from `KeyboardInterrupt`, deliberately bypassing ordinary `except Exception` algorithm fallback handlers. Catch it explicitly at an evaluation boundary. It is distinct from deadline errors (`TimeBudgetExceeded`, `E_BUDGET_TIME`) and the legacy process-wide `interrupt_all()`.

## Native C++ API

`core/abort.hpp` provides `AbortController`, `AbortScope`, `check_abort` and `abort_current`. A scoped one-shot atomic flag is inherited through the existing `CancelToken`/`WorkerScope` path by parallel kernels. `check_deadline` also checks the scoped abort state; GIL-releasing bound operations check it at entry. Cancellation throws a normal C++ exception and uses stack unwinding, never asynchronous thread cancellation or a long jump across FLINT frames. Native pool workers restore their previous cancellation state before reuse.

Only flags for the targeted scope are set. Other threads/calculations keep running. No process-global interrupt is used by the preserving notebook Stop path. The control channel carries the exact request ID; late requests cannot cancel a later evaluation.

## Responsiveness and continuation limits

Cancellation is cooperative. A single FLINT/Arb call, foreign callback or other code without checkpoints may finish before it observes abort. The notebook leaves a preserving abort pending rather than automatically escalating that request to a kill when its original wall timer expires; RSS and cumulative CPU/resource limits still apply. Force stop is the explicit destructive escape hatch.

Aborted means stopped, not paused. You can continue research with the retained context, inspect completed script state or rerun a changed expression. Resuming a long factorization or integration from its exact internal step needs algorithm-specific checkpoints; this release does not save a native call stack or serialize internal algorithm state.

## Evidence

The complete native test suite passes (83 cases), including four targeted tests with 17 assertions for one-shot behavior, nested scopes, independent threads, parallel cancellation and pool reuse. Focused Python tests cover immutable expression/CBOR/context preservation, external abort of expansion and a script loop, retained bindings/functions and repeated execution. WFolio tests verify the same PID/session survives, old artifacts stay readable, late request fencing and explicit force-stop loss of state. The browser workflow aborts a real expansion and evaluates a function using earlier bindings in the same session.
