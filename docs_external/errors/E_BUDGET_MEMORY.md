# E_BUDGET_MEMORY

**Class:** `MemoryBudgetExceeded` (`BudgetExceeded`, `WolfSymbError`, `Exception`)

A computation would need, or already uses, more memory than its budget.

## Causes

- Exact linear algebra whose predicted working copy or result exceeds `max_bytes=` (default a quarter of physical memory).
- Resident memory of the process above the limit of an enclosing `memory_limit(bytes)` scope.

## Fixes

- Raise `max_bytes=` or the limit, cut the problem first (`independent_rows`, modular methods), or free memory held by other data.

## Example

```python
w.null_space(w.SparseArray({(0, 0): 1, (0, 2): 3}, (1, 3)), max_bytes=10)
```

```text
MemoryBudgetExceeded (E_BUDGET_MEMORY): NullSpace: the dense working copy needs about 96 bytes, over max_bytes = 10 bytes; pass a larger max_bytes=
```

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
