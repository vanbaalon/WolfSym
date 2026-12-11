# E_IO_LIMIT

**Class:** `DataLimitError` (`WolfSymbError`, `ValueError`, `Exception`)

The input exceeds a reading limit: MaxBytes, MaxDepth, MaxElements or MaxExponent.

## Causes

- Deeply nested data, a very large file, or an exact decimal such as 1e999999999.

## Fixes

- Raise the limit explicitly if the input is trusted ("MaxDepth" -> 100000, max_depth=...).
- Read decimals as machine numbers ("Numbers" -> "Machine") when exactness is not needed.

## Example

```ws
parseData("[[[[1]]]]", "JSON", "MaxDepth" -> 2)
```

```text
ScriptError (E_IO_LIMIT): <script>:1: DataLimitError: JSON nesting deeper than 2 ("MaxDepth")
  in: parseData("[[[[1]]]]", "JSON", "MaxDepth" -> 2)
```

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
