# Data import and export: JSON, JSON Lines, CBOR, MessagePack

Reading and writing data files, fast and exactly when asked. The codecs are C++ (`cpp/io/`); Python
(`wolfsymb.dataio`), scripts (`readData`, `writeData`, `parseData`, `formatData`, `dataInfo`, `dataFormats`) and
Mathematica (`Import`, `Export`, `ImportString`, `ExportString` inside `WolfSymb[...]`, or `WImport`, `WExport`) use
the same code.

Formats (this stage): JSON (RFC 8259, checked as I-JSON text), JSON Lines (parallel and streamed), CBOR (RFC 8949
with exact big integers, rationals, decimal fractions and RFC 8746 typed arrays) and MessagePack. Files ending in
`.gz`, `.bz2` or `.xz` are decompressed and compressed transparently. The plan for the next formats (CSV, NPY,
Matrix Market, HDF5, Parquet, ...) is `docs_external/development/data-io-plan.md`.

Exactness.
- Integers of any size stay exact (also past Python's 4300-digit limit).
- Decimals: Python reads machine floats by default (`numbers="float"`), exact on request (`"fraction"`, `"expr"`,
  `"decimal"`, `"string"`). Scripts and Mathematica read them exactly by default (as the converter reads decimals)
  and as machine numbers with `"Numbers" -> "Machine"`.
- Writing never rounds silently: 1/4 is written as `0.25`, 1/3 is an `E_IO_TYPE` error in JSON unless
  `"Rationals" -> "Real"` or `"String"`, and CBOR writes it exactly (tag 30).
- Values that only CBOR or MessagePack have read back as `Tagged`, `Ext` and `Simple` values and write out unchanged.

Conformance: all 318 JSONTestSuite parsing cases (95 accepted, 188 rejected, 35 implementation-defined with the
decisions documented in `tests/unit/test_dataio.py`), the RFC 8949 Appendix A examples (decoded, and re-encoded
byte for byte where they are preferred serialisations), MessagePack encodings of every width, and random round trips.

Speed (Apple M-series, `tests/benchmarks/io/bench_io.py`, 50 MB): JSON parsing alone 530-750 MB/s; reading into
Python values 175-290 MB/s (`json.loads`: 100-140), floats into numpy 420 MB/s (json + numpy: 90), JSON Lines with
threads 220 MB/s (line by line `json.loads`: 40), writing 300-360 MB/s (`json.dumps`: 50-110). Mathematica 15
`Import[..., "RawJSON"]` reads the same data at 30-36 MB/s. The limit is building Python objects, not parsing.

## Python

- [`dataio.read`](dataio.read.md) — the data in a file: the format from `format`, the extension or the content; .gz/.bz2/.xz are decompressed.
- [`dataio.write`](dataio.write.md) — writes a file (format from the extension unless given; compressed by a .gz/.bz2/.xz extension); the path.
- [`dataio.loads`](dataio.loads.md) — decodes bytes (or str for text formats).
- [`dataio.dumps`](dataio.dumps.md) — encodes a value as bytes.
- [`dataio.stream`](dataio.stream.md) — the records of a JSON Lines file, read block by block (parsed in parallel).
- [`dataio.info`](dataio.info.md) — what a file holds: format, bytes, compression, kind, length or records, keys.
- [`dataio.formats`](dataio.formats.md) — the registered formats with their names, extensions, specifications and capabilities.

## Scripts and Mathematica

- [`readData`](readData.md) — the data in a file as script values.
- [`writeData`](writeData.md) — writes a file; the path.
- [`parseData`](parseData.md) — the data in a string.
- [`formatData`](formatData.md) — the data as a string (binary formats: one character per byte, as ExportString).
- [`dataInfo`](dataInfo.md) — an association of what a file holds.
- [`dataFormats`](dataFormats.md) — the registered formats, each an association.
