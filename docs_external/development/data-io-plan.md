# Data import and export: plan for the next round (IO0–IO7)

Status (2026-12-11): **IO0-IO3 done**:
- IO0, IO1: registry, detection, compression, options, errors, limits, streaming, the benchmark harness; JSON,
  JSON Lines, CBOR, MessagePack.
- IO2: CSV, TSV, whitespace tables.
- IO3: NPY, NPZ, Matrix Market, raw binary, WXF, and the bridge's WXF transport.

IO4-IO7 are planned. Reference: the guide
[data import and export](../reference/guide-data-io.md); measurements in [benchmarks](../benchmarks.md). It covers reading and writing research data
(JSON, tables, arrays, scientific containers, columnar files, mathematical exchange formats) quickly, exactly when asked,
and in line with each format's specification.

## 1. Where WolfSymb stands

| Exists | Where |
|---|---|
| Binary serialisation of expressions (CBOR, RFC 8949, schema 1, shared subexpressions) | `cpp/io/cbor.*`, `serialize`/`deserialize` |
| Mathematica InputForm and FullForm text, both ways | `to_mathematica`, `from_mathematica`, the converter |
| LaTeX output | `latex` |
| SymPy and FORM interchange | `wolfsymb.interop` |
| Script objects saved as JSON | `save`/`load` (`objects.py`) |
| Session state of the Mathematica bridge (pickle) | `WolfSymbSave`/`WolfSymbRestore` |

The gaps: there is no data import or export. The converter skips `Import` and `Export`, there is no JSON, CSV,
array or container reader, and the Mathematica bridge returns every result as InputForm text.

## 2. Principles

1. **Readers and writers are C++** (`cpp/io/`), behind thin Python and script wrappers, like the rest of the kernel.
   Python libraries (h5py, pyarrow, uproot) serve only as optional adapters where a native reader is not yet worth
   building, and they are labelled as such.
2. **Exact when asked, never lossy without saying so.**
   - Integers of any size stay exact.
   - Decimals follow the `"Numbers"` option:
     - `Automatic`: machine reals in packed arrays, exact integers.
     - `"Exact"`: the rational the decimal string denotes.
     - `"Ball"`: an Arb ball with the digits given.
     - `"Machine"`.
   - A value that does not fit the requested type is an error with its position, never a silent rounding.
   - Writers produce the shortest round-trip decimal for machine reals.
3. **Fast paths for the common shapes.** Homogeneous numeric arrays go straight into `PackedMatrix`/`NumericArray`
   (zero copy from memory-mapped files where the format allows it). Text formats parse with SIMD-friendly scanners
   and multi-threaded chunking. Lists of records become associations only when asked.
4. **Specification compliance is tested, not assumed.** Every format has a conformance corpus from its maintainers
   or reference implementation (§6) and round-trip property tests. Text parsers are fuzzed.
5. **Safe by default.** No reader runs code: no pickle, no Python `eval`, no YAML tags that construct objects,
   no external XML entities. Size limits (`"MaxBytes"`, `"MaxDepth"`, `"MaxElements"`) apply, and errors report the
   byte offset, line and column.
6. **One registry.** The format is detected from the extension, then the magic bytes. `dataFormats[]` lists every
   format with its capabilities (read, write, lazy, streaming, exact numbers, expressions).

## 3. Interface

| Script (FacetIR, camelCase) | Python (`wolfsymb.dataio`) | Mathematica |
|---|---|---|
| `readData(path, format, opts)` | `read(path, format=None, **opts)` | `Import[file, fmt, opts]` (converter) |
| `writeData(path, value, format, opts)` | `write(path, value, format=None, **opts)` | `Export[file, expr, fmt]` |
| `parseData(text, format, opts)` | `loads(data, format, **opts)` | `ImportString[s, fmt]` |
| `formatData(value, format, opts)` | `dumps(value, format, **opts)` | `ExportString[e, fmt]` |
| `dataInfo(path)` | `info(path)` | `Import[file, "Elements"]` |
| `dataFormats[]` | `formats()` | `$ImportFormats` subset |

- `import` and `export` are already taken by script modules, hence the `*Data` names. The Python package is
  `wolfsymb.dataio` (not `wolfsymb.io`, which a script run from inside the package directory would take for the
  standard library's `io`).
- Elements follow Mathematica's names where they exist: `"Data"`, `"Dataset"`, `"RawJSON"`, `"Elements"`,
  `"Rules"`, `"SparseArray"`, `"Datasets"` (HDF5), and `"Header"`/`"HeaderLines"` (CSV).
- Containers read lazily: `readData("run.h5", "HDF5", "Dataset" -> "/beta/rho", "Part" -> {1 ;; 100, All})`.

Value model:

| Format value | WolfSymb value |
|---|---|
| Object or record | association |
| Array or list | list |
| Numeric array | `PackedMatrix`/`NumericArray`; `SparseArray` for coordinate formats |
| String | string |
| Expression (as Mathematica text, FacetIR JSON, WXF or MathML) | `Expr` (with `"Expressions" -> True` for strings) |

## 4. Formats

The tiers group formats by how widely they are used for research data and by how much each one unlocks. Every
format gets read and write unless it is marked R (read only).

### Tier 1: exchange and arrays (native C++, no new dependency)

| Format | Specification | Notes |
|---|---|---|
| JSON | RFC 8259, I-JSON (RFC 7493) | Exact big integers; `"Numbers"` policy; FacetIR JSON as the expression encoding |
| JSON Lines / NDJSON | jsonlines.org | Streaming, one record per line; multi-threaded |
| CSV / TSV | RFC 4180 (+ TSV IANA) | Quoting, embedded newlines, BOM, header detection, column type inference, Fortran `D` exponents |
| Whitespace tables (`.dat`, `.txt`) | — | Comments (`#`, `%`), ragged rows reported |
| NPY / NPZ | NumPy format v1.0–3.0 | All numeric dtypes, both byte orders, C and Fortran order, memory-mapped |
| Matrix Market | NIST MM format | coordinate/array; real, integer, complex, pattern; general/symmetric/skew/Hermitian; exact integers |
| CBOR (data) | RFC 8949, RFC 8746 typed arrays | Extends the existing expression CBOR to data |
| MessagePack | msgpack spec | |
| WXF | Wolfram WXF spec | Expressions and packed/numeric arrays both ways; also the bridge's binary transport (§7) |
| Raw binary | — | dtype, byte order, shape, offset |

### Tier 2: scientific containers

| Format | Specification | Route |
|---|---|---|
| HDF5 | HDF5 1.8–1.14 | libhdf5 (optional CMake dependency); groups, datasets, attributes, chunked/compressed, slices; h5py adapter until the native link lands |
| NetCDF | CDF-1/2/5 classic (native reader/writer), netCDF-4 (through HDF5) | CF metadata kept as attributes |
| MATLAB `.mat` | v5 (native), v7.3 (HDF5) | Numeric, sparse, cell, struct, char |
| Zarr | v2 and v3 | Native, codecs gzip/zstd/blosc (optional) |
| FITS | FITS 4.0 | Images and binary tables, header keywords |

### Tier 3: columnar and tabular

| Format | Specification | Route |
|---|---|---|
| Apache Parquet | parquet-format | Arrow C++ (optional) or pyarrow adapter; column selection, predicate-free row groups |
| Arrow IPC / Feather v2 | Arrow columnar format | Same route; zero copy for numeric columns |
| SQLite | SQLite 3 file format | Vendored amalgamation; `readData(db, "SQLite", "Query" -> ...)` |
| Excel `.xlsx` | ECMA-376 | R: sheets as tables |

### Tier 4: mathematical exchange

| Format | Notes |
|---|---|
| MathML 3/4 | Presentation export; Content MathML both ways |
| OpenMath 2 (XML) | Content dictionaries for arith1, transc1, nums1, polyd1, linalg2 |
| LaTeX | Export exists; import of a math subset (fractions, powers, standard functions, matrices) |
| Computer-algebra text dialects | Maple, Sage/Python, SymPy `srepr`, PARI/GP, GAP, Singular, Macaulay2, Magma, Maxima: polynomials, rational functions, matrices (FORM exists) |
| Mathematica `.m`/`.wl` data | Exists through the parser; `Get`-style data files are mapped in the converter |

### Tier 5: domain formats and configuration

| Format | Notes |
|---|---|
| YAML 1.2 (core schema), TOML 1.0, XML 1.0 | Metadata and configuration; no tags that construct objects, no external entities |
| SLHA, LHE, HepMC3 (ASCII) | Particle physics parameter and event files |
| ROOT TTree | R through the uproot adapter |
| VTK (legacy, VTU) | Export of sampled fields for visualisation tools |

Considered, not planned: images and audio as data, GRIB, proprietary spreadsheet writers.

## 5. Stages

| Stage | Content | Accepted when |
|---|---|---|
| IO0 | Registry, detection, value model, options, error codes (`E_IO_FORMAT`, `E_IO_PARSE`, `E_IO_LIMIT`, `E_IO_TYPE`), limits, streaming interface, benchmark harness and corpus, reference page | Formats register declaratively; errors carry offsets; harness compares against Mathematica `Import` and the Python reference libraries |
| IO1 | JSON, JSON Lines, FacetIR JSON, CBOR data, MessagePack | JSONTestSuite: all `y_` accepted, all `n_` rejected, `i_` documented; numeric arrays ≥ 1 GB/s parse and write |
| IO2 | CSV/TSV, whitespace tables | RFC 4180 and csv-spectrum cases pass; numeric CSV ≥ 500 MB/s with threads; type inference documented |
| IO3 | NPY/NPZ, Matrix Market, raw binary, WXF; the bridge's WXF transport | NumPy-generated fixtures for every dtype/order/version round-trip bit-exactly; NIST MM samples; WXF round-trips against Mathematica (headless) |
| IO4 | HDF5, NetCDF, MAT, Zarr, FITS | Fixtures from h5py, netCDF4/Unidata samples, SciPy MAT tests, zarr-python v2/v3, astropy FITS samples; lazy slices read only the chunks they need |
| IO5 | Parquet, Arrow IPC/Feather, SQLite, xlsx (R) | parquet-testing and arrow-testing files; zero copy for numeric columns |
| IO6 | MathML, OpenMath, LaTeX import subset, CAS text dialects | Round trips on the C0 expression corpus; each dialect checked against its system where available |
| IO7 | YAML, TOML, XML, SLHA, LHE, HepMC3, ROOT (R), VTK | Official test suites (yaml-test-suite, toml-test); sample files from the HEP tools |

Order: IO0 → IO1 → IO3 (the WXF transport also answers the bridge feedback) → IO2 → IO4 → IO5 → IO6 → IO7.

### 5.1 IO0 and IO1 as built

- C++: `cpp/io/data.hpp` (the tape, errors with offsets, the writer interface), `cpp/io/json.cpp` (iterative strict
  parser, JSON Lines in parallel blocks, writer), `cpp/io/cbor_data.cpp` (CBOR and MessagePack); `fast_float`
  vendored in `cpp/third_party/` for decimal-to-double conversion. `bindings/dataio.cpp` converts tapes to Python
  values under the number, object, duplicate and array policies, and Python values to writers.
- Python: `wolfsymb.dataio` (`read`, `write`, `loads`, `dumps`, `stream`, `info`, `formats`, `detect`; `Tagged`,
  `Ext`, `Simple`, `RawNumber`); scripts: `readData`, `writeData`, `parseData`, `formatData`, `dataInfo`,
  `dataFormats`; the converter maps `Import`, `Export`, `ImportString`, `ExportString`; the Mathematica package
  gains `WImport`, `WExport`.
- Conformance: JSONTestSuite (318 cases), RFC 8949 Appendix A (82 vectors; `f818` is rejected as RFC 8949 requires),
  MessagePack encodings of every width, 300 random round trips per format; `tests/unit/test_dataio.py`,
  `tests/cpp/test_dataio.cpp`.
- Speed against the §5 gates: parsing meets them in C++ (530-750 MB/s) but reading into Python values reaches
  175-290 MB/s (numpy 420 MB/s); the 1 GB/s gate stays open for IO3, where arrays go to packed buffers without
  Python objects. All cases are 1.3-6 times Python's `json` and 5-10 times Mathematica's `Import`.

### 5.2 IO2 and IO3 as built

- **C++:**
  - `cpp/io/csv.{hpp,cpp}` tokenizes RFC 4180 and infers types per column. Tables become a tape of rows, records or
    columns, so the number policies and numpy arrays of IO1 apply. A threaded numeric path writes doubles straight
    into a numpy buffer.
  - `cpp/io/arrays.{hpp,cpp}`: the NPY header parser (a literal parser, no evaluation) and writer (numpy's exact
    padding and version choice); Matrix Market (threaded blocks, exact text kept on request); WXF reader and
    writer, FullForm ↔ WXF with packing and context qualification.
  - Bindings in `bindings/dataio.cpp` (`csv_dump`, `table_info`, `npy_header_*`, `mm_*`, `wxf_*`).
- **Python:** `wolfsymb.dataio` registers CSV, TSV, Table, NPY, NPZ, MatrixMarket, WXF and Raw; numpy and zip
  handling is in `wolfsymb.dataio.arrays`. Scripts read lists, exact `SparseArray`s and WolfSymb expressions
  (`readData` options such as `"Output"`, `"Header"`, `"Sparse"`).
- **Bridge:**
  - `"transport": "wxf"|"auto"` in eval requests. Integer arrays are packed with no text built; other values go
    through FullForm, with `ToExpression[..., InputForm]` for the rest.
  - Replies over 1 MB go through a file.
  - The package sends `Names["System`*"]` at start and its `$Context` with each request, so that symbols
    deserialize where text would have put them.
  - `$WolfSymbTransport` in the package.
- **Conformance:** csv-spectrum and the RFC 4180 examples; numpy fixtures (16 dtypes × byte order × memory order,
  versions 1-3) byte for byte; Matrix Market against scipy for every field and symmetry, and the NIST sample; WXF
  files written and read back by Mathematica (`tests/data/io/wxf`); the live bridge checks in
  `tests/mathematica/ws_transport.wls`; fuzzing of every reader and round trips (`tests/fuzz`).
  - `tests/unit/test_dataio_tables_arrays.py`, `tests/cpp/test_arrays.cpp`.
- **Gates:**
  - IO2: the numeric CSV gate (≥ 500 MB/s with threads) is met: 2,200-2,800 MB/s with threads, 520-570 MB/s on
    one.
  - IO3: met: bit-exact NPY fixtures, NIST and scipy Matrix Market, WXF round trips against Mathematica.
  - IO1: the 1 GB/s gate for numeric arrays is met by the NPY and WXF packed paths (no copy) and by numeric CSV.
- **Not done:**
  - CSV in encodings other than UTF-8 (decode first).
  - WXF transport of machine reals, which WolfSymb results rarely hold.
  - Nothing in the converter: `Import`/`Export` already map to `readData`/`writeData`, so `Import["x.csv"]`
    and `Import["m.mtx"]` inside `WolfSymb[...]` use the new readers (checked against Mathematica's `Import` in
    `ws_transport.wls`).

## 6. Conformance and performance

- **Conformance corpora**, vendored or fetched by a script into `tests/data/io/`:
  - JSONTestSuite.
  - RFC 4180 and csv-spectrum cases.
  - NumPy-generated NPY fixtures.
  - NIST Matrix Market samples.
  - HDF5, h5py, Unidata, SciPy, zarr-python and astropy fixtures.
  - apache/parquet-testing and apache/arrow-testing.
  - yaml-test-suite and toml-test.
- **Round trips**: property tests over random values for every reader/writer pair, including exact rationals and
  big integers where the format can hold them.
- **Fuzzing**: every text parser joins `tests/fuzz/`.
- **Benchmarks** (`tests/benchmarks/io/`): files of 1 MB, 100 MB and 1 GB, numeric and mixed, against Mathematica
  `Import`/`Export` and against orjson, numpy, pyarrow and h5py. The targets in §5 are the gates; each measured
  result is recorded in `docs_external/benchmarks.md`.

## 7. The Mathematica bridge

- Results above a size threshold travel as WXF (`"transport": "wxf"`, decoded with `BinaryDeserialize`) instead of
  InputForm text (IO3).
- `WolfSymbImport`/`WolfSymbExport` call the native readers through the session for formats Mathematica reads slowly
  or not at all (exact big-integer JSON, Zarr, lazy HDF5 slices).
- The converter maps `Import`, `Export`, `ImportString`, `ExportString`, `ReadList` and `BinaryRead` to the
  `*Data` functions.

## 8. Dependencies and ownership

- **Vendored, header-only or single-file (MIT/BSD/zlib/public domain):**
  - a JSON scanner (yyjson or simdjson class);
  - fast_float;
  - miniz for NPZ/xlsx zip;
  - zstd;
  - the SQLite amalgamation.
- **Optional system libraries behind CMake options:** libhdf5 and Arrow C++. Python adapters (h5py, pyarrow,
  uproot) are optional extras.
- **Agreement with other owners:** new dependencies and extras need the packaging owner. The converter mappings in
  §7 go through the converter's owner. Array types (`PackedMatrix`, `NumericArray`, `SparseArray`) are shared with
  the numerical stages, and the zero-copy interface is agreed with them before IO3.
