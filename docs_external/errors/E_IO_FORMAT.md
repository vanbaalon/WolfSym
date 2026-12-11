# E_IO_FORMAT

**Class:** `DataFormatError` (`WolfSymbError`, `ValueError`, `Exception`)

The data format is unknown, cannot be told from the file, or has no reader or writer yet.

## Causes

- A format name that is not registered (dataFormats() lists them).
- A file without a known extension whose first bytes do not identify the format.

## Fixes

- Give the format explicitly: readData(path, "JSON") or dataio.read(path, "CBOR").
- See docs_external/development/data-io-plan.md for the formats still to come.

## Example

```ws
parseData("a,b", "Parquet")
```

```text
ScriptError (E_IO_FORMAT): <script>:1: DataFormatError: unknown data format 'Parquet'; known: JSON, JSONLines, CBOR, MessagePack, CSV, TSV, Table, NPY, NPZ, MatrixMarket, WXF, Raw
  in: parseData("a,b", "Parquet")
```

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
