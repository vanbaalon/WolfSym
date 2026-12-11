# Data import and export: JSON, CBOR, MessagePack, CSV, NPY, Matrix Market, WXF

Reading and writing data files, fast and exactly when asked. The codecs are C++ (`cpp/io/`); Python
(`wolfsymb.dataio`), scripts (`readData`, `writeData`, `parseData`, `formatData`, `dataInfo`, `dataFormats`) and
Mathematica (`Import`, `Export`, `ImportString`, `ExportString` inside `WolfSymb[...]`, or `WImport`, `WExport`) use
the same code.

Formats:
- Exchange: JSON (RFC 8259, checked as I-JSON text), JSON Lines (parallel and streamed), CBOR (RFC 8949 with exact
  big integers, rationals, decimal fractions and RFC 8746 typed arrays), MessagePack.
- Tables: CSV (RFC 4180), TSV, whitespace tables (`.dat`, `#` and `%` comments).
  - Quoted fields may hold delimiters, line breaks and doubled quotes; CRLF, LF and CR line ends; a UTF-8 BOM is
    skipped; blank lines are skipped.
  - Column types are inferred over the whole column: integer (no leading zeros: `007` stays text), real (with `e`
    or Fortran `d` exponents, `inf`, `nan`), boolean, else string. Empty cells are null in typed columns and "" in
    text columns.
  - The first row is a header when every cell in it is text and some column below is typed (`header=` forces it).
  - Output: rows (as written, the header first), `"records"` (dicts), `"columns"` (a dict of columns), `"array"`
    (data only; a numpy array with `arrays="numpy"`, parsed in parallel without Python objects).
- Arrays:
  - NPY (format 1.0, 2.0, 3.0: every numeric dtype, both byte orders, C and Fortran order, `mmap=True`; written
    byte for byte as numpy writes it; object arrays, which are pickles, are refused) and NPZ.
  - Matrix Market: coordinate and array forms, real, integer (exact beyond 64 bits), complex and pattern;
    symmetric, skew-symmetric and Hermitian storage expanded. Results are coordinate dicts, SciPy sparse arrays
    (`sparse="scipy"`) or exact WolfSymb `SparseArray`s (`sparse="wolfsymb"`; the default in scripts).
  - Raw binary: `dtype`, `shape`, `offset`, `order`.
- WXF (Mathematica's `BinarySerialize` format, plain and compressed): numbers, strings, lists, associations,
  packed and numeric arrays (numpy arrays), Rational and Complex, and expressions (FullForm; WolfSymb expressions
  with `expressions="wolfsymb"`). Lists of 16 or more machine integers or reals are written as packed arrays.

Files ending in `.gz`, `.bz2` or `.xz` are decompressed and compressed transparently. The plan for the next formats
(HDF5, NetCDF, Parquet, SQLite, ...) is `docs_external/development/data-io-plan.md`.

The Mathematica package uses WXF for large results of integer lists and arrays (`$WolfSymbTransport`).
- 300,000 integers arrive in 0.26 s instead of 0.92 s, as a packed array.
- Symbolic results stay text, which Mathematica parses as fast as it reads WXF.

Exactness.
- Integers of any size stay exact (also past Python's 4300-digit limit).
- Decimals: Python reads machine floats by default (`numbers="float"`), exact on request (`"fraction"`, `"expr"`,
  `"decimal"`, `"string"`). Scripts and Mathematica read them exactly by default (as the converter reads decimals)
  and as machine numbers with `"Numbers" -> "Machine"`.
- Writing never rounds silently: 1/4 is written as `0.25`, 1/3 is an `E_IO_TYPE` error in JSON unless
  `"Rationals" -> "Real"` or `"String"`, and CBOR writes it exactly (tag 30).
- Values that only CBOR or MessagePack have read back as `Tagged`, `Ext` and `Simple` values and write out unchanged.

Conformance:
- JSON: all 318 JSONTestSuite parsing cases (95 accepted, 188 rejected, 35 implementation-defined, with the
  decisions documented in `tests/unit/test_dataio.py`).
- CBOR: the RFC 8949 Appendix A examples (decoded, and re-encoded byte for byte where they are preferred
  serialisations). MessagePack: encodings of every width.
- CSV: the csv-spectrum cases and the RFC 4180 examples.
- NPY: numpy-written files for 16 dtypes × 2 byte orders × 2 memory orders × 3 versions, read and rewritten byte
  for byte.
- Matrix Market: every field and symmetry against `scipy.io`, and the NIST sample.
- WXF: 23 values written by Mathematica 14 (plain and compressed) and read back by Mathematica.
- Random round trips for every format; the text parsers are fuzzed (`tests/fuzz`).

Speed (Apple M-series, `tests/benchmarks/io/bench_io.py`, 50 MB): see the [benchmarks](../benchmarks.md#data-import-and-export-11-december-2026).
- JSON: parsing alone 530-750 MB/s; reading into Python values 175-380 MB/s (`json.loads`: 100-150); JSON Lines
  with threads 310 MB/s.
- CSV: numeric tables into numpy at 2,200-2,800 MB/s with threads and 540 MB/s on one thread (`np.loadtxt`: 120;
  Mathematica `Import`: 30); typed records 90 MB/s (`csv.DictReader`, strings only: 50); writing 100-270 MB/s.
- Matrix Market: 3,500 MB/s (`scipy.io.mmread`: 3,300).
- NPY and WXF packed arrays are read without copying the data.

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
