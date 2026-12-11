# E_IO_PARSE

**Class:** `DataParseError` (`WolfSymbError`, `ValueError`, `Exception`)

The input is not valid in its data format; the error gives the line, column and byte offset.

## Causes

- Malformed text (a trailing comma, a missing quote, a leading zero), invalid UTF-8, a lone surrogate in a JSON \u escape, a duplicate key under "Duplicates" -> "Error".
- Truncated binary data (CBOR, MessagePack) or bytes after the last item.

## Fixes

- Fix the input at the reported position.
- For JSON with comments, trailing commas or NaN: "Lenient" -> True (lenient=True).
- For several CBOR or MessagePack items one after another: "Sequence" -> True.

## Example

```ws
parseData("[1, 2,]", "JSON")
```

```text
ScriptError (E_IO_PARSE): <script>:1: DataParseError: JSON: unexpected character ']' at line 1, column 7 (byte 6)
  in: parseData("[1, 2,]", "JSON")
            ^
```

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
