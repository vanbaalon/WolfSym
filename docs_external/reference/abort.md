# abort

> `abort(controller=None)`  
> targeted calculation abort that retains session context; see also `AbortController` and `abort_scope`.

*Module:* `wolfsymb`

## Details

- `.ws` scripts use `abort()`.
- See [abort and continuation](../abort-and-continue.md) for Python/C++ scope APIs, notebook controls, retained state, exception semantics and non-cooperative call limits.
- The stop raises `OperationAborted` (`E_ABORTED`), which derives from `KeyboardInterrupt`.

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `controller` | AbortController \| None | `None` | the scope to stop; None stops the current one |

## Errors

- `E_ABORTED`: raised in the stopped calculation

## Related functions

[`interrupt_all`](interrupt_all.md) · [`time_limit`](time_limit.md) · [`budget`](budget.md) · [`errors`](errors.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
