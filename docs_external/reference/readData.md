# readData

> `readData(path, format, options)`  
> the data in a file as script values.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Import[file]`, `Import[file, "JSON"]` (objects as lists of rules), `"RawJSON"` (associations), `"JSONLines"`, `"CBOR"`, `"MessagePack"`. Options as rules: `"Numbers"` -> `"Exact"` (default) | `"Machine"` | `"Decimal"` | `"String"`, `"Duplicates"`, `"Lenient"`, `"MaxDepth"`, `"MaxElements"`, `"MaxExponent"`, `"MaxBytes"`, `"Overflow"`, `"Expressions"` -> `"FacetIR"` | `"Text"`, `"Sequence"`.
- null reads as Null, true and false as True and False.
- Tables (`"CSV"`, `"TSV"`, `"Table"`): `"Header"` -> True | False | Automatic, `"Output"` -> `"Rows"` | `"Records"` | `"Columns"` | `"Array"`, `"Delimiter"` (`"FieldSeparators"`), `"Quote"`, `"Comment"`, `"Types"` -> `"String"`, `"Missing"`, `"HeaderLines"` (lines skipped), `"Strict"`. Numbers are exact by default.
- Arrays (`"NPY"`, `"NPZ"`, `"MatrixMarket"`, `"WXF"`, `"Raw"`) come back as lists; Matrix Market as an exact `SparseArray` (`"Sparse"` -> `"COO"` for the coordinate lists); WXF expressions as WolfSymb expressions. Raw: `"DataType"`, `"Dimensions"`, `"Offset"`.

## Examples

### Basic examples

```ws
writeData("/tmp/wolfsymb_doc.json", association("x" -> {1, 2}, "y" -> 1/4))
readData("/tmp/wolfsymb_doc.json")
readData("/tmp/wolfsymb_doc.json", "RawJSON")
```
```text
/tmp/wolfsymb_doc.json
{x -> {1, 2}, y -> 1/4}
<|x -> {1, 2}, y -> 1/4|>
```

## Errors

- `E_IO_FORMAT`: unknown or undetectable format
- `E_IO_PARSE`: malformed input (line, column, offset)
- `E_IO_LIMIT`: a reading limit is exceeded
- `E_IO_TYPE`: a value the format cannot hold as asked

## Related functions

[`writeData`](writeData.md) · [`parseData`](parseData.md) · [`dataio.read`](dataio.read.md)

## Guides

[Data import and export: JSON, CBOR, MessagePack, CSV, NPY, Matrix Market, WXF](guide-data-io.md)
