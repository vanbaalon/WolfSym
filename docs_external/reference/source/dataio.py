"""Reference sources: data import and export (wolfsymb.dataio; data-io-plan stages IO0 and IO1)."""

from build_reference import entry

G = ["data-io"]

GUIDE = dict(
    name="data-io",
    title="Data import and export: JSON, JSON Lines, CBOR, MessagePack",
    summary="""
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
""",
    sections=[
        ("Python", ["dataio.read", "dataio.write", "dataio.loads", "dataio.dumps", "dataio.stream", "dataio.info",
                    "dataio.formats"]),
        ("Scripts and Mathematica", ["readData", "writeData", "parseData", "formatData", "dataInfo", "dataFormats"]),
    ],
)

SETUP = "from wolfsymb import dataio\nimport tempfile, os\nfrom fractions import Fraction\ntmp = tempfile.mkdtemp()"

READ_OPTIONS = {
    "numbers": "\"float\" (default) | \"fraction\" | \"decimal\" | \"expr\" | \"string\": decimals (integers stay exact)",
    "objects": "\"dict\" (default) | \"pairs\" (lists of (key, value): order, duplicates, any key)",
    "duplicates": "\"last\" (default) | \"first\" | \"error\"",
    "arrays": "\"list\" (default) | \"numpy\": rectangular numeric arrays as numpy arrays",
    "expressions": "None | \"facet\" (FacetIR objects become expressions) | \"text\" (strings parsed as Mathematica)",
    "lenient": "JSON comments, trailing commas, NaN, Infinity",
    "overflow": "\"error\" (default) | \"inf\": decimals beyond the double range",
    "max_depth": "10000", "max_elements": "none", "max_exponent": "100000 (exact decimals)", "max_bytes": "none",
    "threads": "JSON Lines threads (default: all cores)", "sequence": "CBOR/MessagePack item sequences",
}
WRITE_OPTIONS = {
    "indent": "JSON indentation (None: compact)", "ensure_ascii": "\\u escapes for non-ASCII",
    "sort_keys": "sort object keys",
    "rationals": "\"exact\" (default) | \"string\" | \"real\"",
    "nonfinite": "\"error\" (default) | \"null\" | \"literal\"",
    "bigints": "\"native\" (default) | \"string\"", "bytes": "\"error\" | \"base64\" (JSON)",
    "expressions": "\"text\" (InputForm, default) | \"facet\" | \"error\"",
    "compression": "\"gzip\" | \"bz2\" | \"xz\" (default: from the extension)",
}
ERRORS = {"E_IO_FORMAT": "unknown or undetectable format", "E_IO_PARSE": "malformed input (line, column, offset)",
          "E_IO_LIMIT": "a reading limit is exceeded", "E_IO_TYPE": "a value the format cannot hold as asked"}


def P(name, usage, examples, details=(), options=None, related=()):
    return entry("dataio." + name, usage, module="wolfsymb.dataio", setup=SETUP, examples={"Basic examples": examples},
                 details=list(details), options=options or {}, errors=ERRORS, related=list(related), guides=G)


def S(name, usage, aliases, examples, details=(), related=()):
    return entry(name, usage, module="wolfsymb.script", aliases=list(aliases), details=list(details),
                 examples={"Basic examples": examples}, errors=ERRORS, related=list(related), guides=G)


ENTRIES = [
    P("read", [("read(path, format=None, **options)", "the data in a file: the format from `format`, the extension or "
                                                      "the content; .gz/.bz2/.xz are decompressed.")],
      ["p = os.path.join(tmp, 'a.json'); open(p, 'w').write('{\"x\": [1, 2.5], \"big\": 123456789012345678901234567890}')",
       "dataio.read(p)", "dataio.read(p, numbers='fraction')"],
      options=READ_OPTIONS, related=["dataio.write", "dataio.stream", "readData"]),
    P("write", [("write(path, value, format=None, **options)", "writes a file (format from the extension unless given; "
                                                               "compressed by a .gz/.bz2/.xz extension); the path.")],
      ["p = dataio.write(os.path.join(tmp, 'b.cbor.gz'), {'q': Fraction(1, 3), 'n': 10**30})",
       "dataio.read(p)"],
      options=WRITE_OPTIONS, related=["dataio.read", "writeData"]),
    P("loads", [("loads(data, format='JSON', **options)", "decodes bytes (or str for text formats).")],
      ["dataio.loads(b'{\"a\": 0.1, \"b\": [1, null, true]}')",
       "dataio.loads('[0.1, 1e-3]', numbers='fraction')",
       "dataio.loads('[[1, 2], [3, 4]]', arrays='numpy')",
       "dataio.loads(b'\\xd8\\x1e\\x82\\x01\\x03', 'CBOR')"],
      details=["Strict RFC 8259: no trailing commas, comments, leading zeros, NaN; text must be UTF-8 and \\u escapes "
               "may not leave lone surrogates (I-JSON). `lenient=True` accepts comments, trailing commas, NaN and "
               "Infinity."],
      options=READ_OPTIONS, related=["dataio.dumps"]),
    P("dumps", [("dumps(value, format='JSON', **options)", "encodes a value as bytes.")],
      ["dataio.dumps({'a': [1, 2.5, Fraction(1, 4)], 'b': None})",
       "dataio.dumps(Fraction(1, 3), rationals='string')",
       "dataio.dumps({'b': 1, 'a': [1]}, indent=2, sort_keys=True).decode()",
       "dataio.dumps([1, 'x', b'\\x00'], 'MessagePack')"],
      details=["Python values map directly; Fraction and exact WolfSymb numbers are written exactly, Decimal and "
               "RawNumber as the decimal they hold, numpy arrays as nested lists, associations as objects, other "
               "expressions as Mathematica InputForm text (or FacetIR objects with expressions='facet')."],
      options=WRITE_OPTIONS, related=["dataio.loads"]),
    P("stream", [("stream(path, format=None, block_bytes=8 MiB, **options)", "the records of a JSON Lines file, read "
                                                                              "block by block (parsed in parallel).")],
      ["p = os.path.join(tmp, 'r.jsonl'); open(p, 'w').write('{\"i\": 1}\\n{\"i\": 2}\\n')",
       "[r['i'] for r in dataio.stream(p)]"],
      options=READ_OPTIONS, related=["dataio.read"]),
    P("info", [("info(path, format=None)", "what a file holds: format, bytes, compression, kind, length or records, "
                                          "keys.")],
      ["p = os.path.join(tmp, 'c.json'); open(p, 'w').write('{\"a\": 1, \"b\": [1, 2]}')", "dataio.info(p)"],
      related=["dataio.read", "dataInfo"]),
    P("formats", [("formats()", "the registered formats with their names, extensions, specifications and "
                                "capabilities.")],
      ["[f['name'] for f in dataio.formats()]"], related=["dataFormats"]),
    S("readData", [("readData(path, format, options)", "the data in a file as script values.")], ["Import"],
      ["%ws\nwriteData(\"/tmp/wolfsymb_doc.json\", association(\"x\" -> {1, 2}, \"y\" -> 1/4))\n"
       "readData(\"/tmp/wolfsymb_doc.json\")\nreadData(\"/tmp/wolfsymb_doc.json\", \"RawJSON\")"],
      details=["Mathematica: `Import[file]`, `Import[file, \"JSON\"]` (objects as lists of rules), `\"RawJSON\"` "
               "(associations), `\"JSONLines\"`, `\"CBOR\"`, `\"MessagePack\"`. Options as rules: `\"Numbers\"` -> "
               "`\"Exact\"` (default) | `\"Machine\"` | `\"Decimal\"` | `\"String\"`, `\"Duplicates\"`, `\"Lenient\"`, "
               "`\"MaxDepth\"`, `\"MaxElements\"`, `\"MaxExponent\"`, `\"MaxBytes\"`, `\"Overflow\"`, "
               "`\"Expressions\"` -> `\"FacetIR\"` | `\"Text\"`, `\"Sequence\"`.",
               "null reads as Null, true and false as True and False."],
      related=["writeData", "parseData", "dataio.read"]),
    S("writeData", [("writeData(path, value, format, options)", "writes a file; the path.")], ["Export"],
      ["%ws\nwriteData(\"/tmp/wolfsymb_doc.cbor\", {1/3, 10^30})\nreadData(\"/tmp/wolfsymb_doc.cbor\")"],
      details=["Mathematica: `Export[file, expr]` and `Export[file, expr, fmt]`. Lists of rules and associations "
               "are written as objects. Options: `\"Compact\"` -> False (indented JSON), `\"Indent\"`, "
               "`\"SortKeys\"`, `\"EnsureASCII\"`, `\"Rationals\"` -> `\"Exact\"` | `\"Real\"` | `\"String\"`, "
               "`\"NonFinite\"`, `\"BigIntegers\"`, `\"Bytes\"`, `\"Expressions\"`, `\"Compression\"`."],
      related=["readData", "formatData", "dataio.write"]),
    S("parseData", [("parseData(text, format, options)", "the data in a string.")], ["ImportString"],
      ["%ws\nparseData(\"{\\\"a\\\": 0.1, \\\"b\\\": [1, null]}\", \"RawJSON\")",
       "%ws\nparseData(\"[0.1]\", \"JSON\", \"Numbers\" -> \"Machine\")"],
      related=["formatData", "readData"]),
    S("formatData", [("formatData(value, format, options)", "the data as a string (binary formats: one character per "
                                                           "byte, as ExportString).")], ["ExportString"],
      ["%ws\nformatData({\"a\" -> 1, \"b\" -> {1/4, true}}, \"JSON\")",
       "%ws\nformatData(1/3, \"JSON\", \"Rationals\" -> \"String\")"],
      related=["parseData", "writeData"]),
    S("dataInfo", [("dataInfo(path, format)", "an association of what a file holds.")], [],
      ["%ws\nwriteData(\"/tmp/wolfsymb_doc2.json\", {1, 2, 3})\ndataInfo(\"/tmp/wolfsymb_doc2.json\")"],
      related=["readData", "dataio.info"]),
    S("dataFormats", [("dataFormats()", "the registered formats, each an association.")], [],
      ["%ws\nmap(f |-> f(\"name\"), dataFormats())"], related=["readData", "dataio.formats"]),
]
