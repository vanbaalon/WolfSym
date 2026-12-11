# E_IO_TYPE

**Class:** `DataTypeError` (`WolfSymbError`, `TypeError`, `Exception`)

A value the data format cannot hold under the chosen options; nothing is rounded or dropped silently.

## Causes

- An exact rational such as 1/3 written as a JSON number; NaN or Infinity in JSON; an integer beyond 64 bits in MessagePack; a decimal beyond the machine range read as a machine number.

## Fixes

- Choose how to write it: "Rationals" -> "Real" or "String", "NonFinite" -> "Null", "BigIntegers" -> "String"; or a format that holds it exactly (CBOR).
- Read such decimals exactly: "Numbers" -> "Exact".

## Example

```ws
formatData(1/3, "JSON")
```

```text
ScriptError (E_IO_TYPE): <script>:1: DataTypeError: the exact rational 1/3 has no exact JSON number; choose "Rationals" -> "Real" (nearest double) or "String" ("p/q")
  in: formatData(1/3, "JSON")
```

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
