"""wolfsymb.dataio (data-io-plan IO0/IO1): JSON, JSON Lines, CBOR, MessagePack; conformance, exactness, options,
files, script functions."""

import base64
import gzip
import json
import math
import random
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

import pytest

from wolfsymb import dataio
from wolfsymb.errors import DataFormatError, DataLimitError, DataParseError, DataTypeError, UsageError

ROOT = Path(__file__).resolve().parents[2]
SUITE = ROOT / "tests" / "data" / "io" / "jsontestsuite"

# Implementation-defined cases of JSONTestSuite (i_*): numbers of any size are accepted (they read exactly with
# numbers="fraction"/"expr"; overflow="inf" gives infinities under numbers="float"); text that is not UTF-8 and
# lone surrogates in \u escapes are rejected (I-JSON, RFC 7493); a UTF-8 BOM is skipped; nesting is limited only by
# max_depth (default 10000).
_REJECTED_I = {"i_object_key_lone_2nd_surrogate", "i_string_1st_surrogate_but_2nd_missing",
               "i_string_1st_valid_surrogate_2nd_invalid", "i_string_UTF-16LE_with_BOM",
               "i_string_UTF-8_invalid_sequence", "i_string_UTF8_surrogate_U+D800",
               "i_string_incomplete_surrogate_and_escape_valid", "i_string_incomplete_surrogate_pair",
               "i_string_incomplete_surrogates_escape_valid", "i_string_invalid_lonely_surrogate",
               "i_string_invalid_surrogate", "i_string_invalid_utf-8", "i_string_inverted_surrogates_U+1D11E",
               "i_string_iso_latin_1", "i_string_lone_second_surrogate", "i_string_lone_utf8_continuation_byte",
               "i_string_not_in_unicode_range", "i_string_overlong_sequence_2_bytes",
               "i_string_overlong_sequence_6_bytes", "i_string_overlong_sequence_6_bytes_null",
               "i_string_truncated-utf-8", "i_string_utf16BE_no_BOM", "i_string_utf16LE_no_BOM"}


@pytest.mark.parametrize("path", sorted(SUITE.glob("*.json")), ids=lambda p: p.stem)
def test_json_test_suite(path):
    data = path.read_bytes()
    expect = path.stem[0] == "y" or (path.stem[0] == "i" and path.stem not in _REJECTED_I)
    try:
        dataio.loads(data, "JSON", overflow="inf")
        ok = True
    except (DataParseError, DataLimitError):
        ok = False
    assert ok == expect


def test_json_values_and_numbers():
    v = dataio.loads(b'{"a": [1, -0, 2.5, 1e2, "\\u00e9\\ud83d\\ude00\\n"], "b": null, "c": true}', "JSON")
    assert v == {"a": [1, 0, 2.5, 100.0, "é😀\n"], "b": None, "c": True}
    assert isinstance(v["a"][3], float)
    big = "9" * 5000                         # beyond Python's 4300-digit decimal conversion limit
    assert dataio.loads(big, "JSON") == 10 ** 5000 - 1
    assert dataio.loads("[0.1, 1e-3, -2.5e3]", "JSON", numbers="fraction") == [Fraction(1, 10), Fraction(1, 1000),
                                                                             Fraction(-2500)]
    assert dataio.loads("[0.10]", "JSON", numbers="decimal") == [Decimal("0.10")]
    assert dataio.loads("[0.10]", "JSON", numbers="string") == ["0.10"]
    e = dataio.loads("[0.1, 7]", "JSON", numbers="expr")
    assert [str(x) for x in e] == ["1/10", "7"]
    with pytest.raises(DataTypeError):
        dataio.loads("[1e400]", "JSON")
    assert dataio.loads("[1e400, -1e400, 1e-400]", "JSON", overflow="inf") == [math.inf, -math.inf, 0.0]
    with pytest.raises(DataLimitError):
        dataio.loads("[1e999999999]", "JSON", numbers="fraction")


def test_json_errors_have_positions():
    with pytest.raises(DataParseError) as ex:
        dataio.loads('[1,\n  2,\n  }', "JSON")
    assert ex.value.code == "E_IO_PARSE" and ex.value.where == {"line": 3, "column": 3} and ex.value.data["offset"] == 11
    with pytest.raises(DataParseError):
        dataio.loads('{"a":1,"a":2}', "JSON", duplicates="error")
    assert dataio.loads('{"a":1,"a":2}', "JSON") == {"a": 2}
    assert dataio.loads('{"a":1,"a":2}', "JSON", duplicates="first") == {"a": 1}
    assert dataio.loads('{"a":1,"a":2}', "JSON", objects="pairs") == [("a", 1), ("a", 2)]
    with pytest.raises(DataLimitError):
        dataio.loads("[" * 50 + "]" * 50, "JSON", max_depth=10)
    with pytest.raises(DataLimitError):
        dataio.loads("[1, 2, 3]", "JSON", max_elements=2)
    with pytest.raises(UsageError):
        dataio.loads("1", "JSON", numbrs="float")
    with pytest.raises(DataFormatError):
        dataio.loads("1", "XLSX")


def test_lenient_json():
    assert dataio.loads("/* c */ [1, // x\n NaN, -Infinity,]", "JSON", lenient=True)[2] == -math.inf
    with pytest.raises(DataParseError):
        dataio.loads("[1,]", "JSON")


def test_numpy_arrays():
    np = pytest.importorskip("numpy")
    a = dataio.loads("[[1, 2], [3, 4]]", "JSON", arrays="numpy")
    assert a.dtype == np.int64 and a.shape == (2, 2) and a[1, 0] == 3
    b = dataio.loads("[[1, 2.5], [3, 4]]", "JSON", arrays="numpy")
    assert b.dtype == np.float64 and b[0, 1] == 2.5
    mixed = dataio.loads('{"m": [[1, 2], [3]], "s": [1, "x"], "v": [0.5]}', "JSON", arrays="numpy")
    assert isinstance(mixed["m"], list) and mixed["m"][0].tolist() == [1, 2] and mixed["m"][1].tolist() == [3]
    assert mixed["s"] == [1, "x"] and mixed["v"].tolist() == [0.5]
    assert json.loads(dataio.dumps({"x": np.arange(3), "y": np.float64(1.5)})) == {"x": [0, 1, 2], "y": 1.5}


def test_json_writer():
    assert dataio.dumps({"a": [1, 2.5, 1.0, Fraction(1, 4), True, None, "é\n\"\x01"], "b": 10 ** 30}) == \
        '{"a":[1,2.5,1.0,0.25,true,null,"é\\n\\"\\u0001"],"b":1000000000000000000000000000000}'.encode()
    assert dataio.dumps({"b": 1, "a": [1]}, indent=2, sort_keys=True).decode() == '{\n  "a": [\n    1\n  ],\n  "b": 1\n}'
    assert dataio.dumps(["é😀"], ensure_ascii=True) == b'["\\u00e9\\ud83d\\ude00"]'
    assert dataio.dumps([dataio.RawNumber("0.1000"), Decimal("1.50")]) == b"[0.1000,1.50]"
    with pytest.raises(DataTypeError):
        dataio.dumps(Fraction(1, 3))
    assert dataio.dumps(Fraction(1, 3), rationals="string") == b'"1/3"'
    assert dataio.dumps(Fraction(1, 3), rationals="real") == b"0.3333333333333333"
    with pytest.raises(DataTypeError):
        dataio.dumps(float("nan"))
    assert dataio.dumps([math.nan, math.inf], nonfinite="null") == b"[null,null]"
    assert dataio.dumps([math.inf], nonfinite="literal") == b"[Infinity]"
    assert dataio.dumps(b"\x00\xff", bytes="base64") == b'"AP8="'
    assert dataio.dumps({1: "a", None: "b"}) == b'{"1":"a","null":"b"}'
    for x in [0.1, 1e300, 5e-324, -0.0, 123456789.123, 2.0 ** 60]:
        assert dataio.loads(dataio.dumps(x), "JSON") == x


def test_json_round_trip_random():
    rnd = random.Random(7)

    def gen(d):
        k = rnd.randrange(7 if d < 4 else 5)
        if k == 0:
            return rnd.randint(-10 ** rnd.randint(1, 30), 10 ** rnd.randint(1, 30))
        if k == 1:
            return rnd.uniform(-1e10, 1e10)
        if k == 2:
            return "".join(rnd.choice("ab\"\\\n\té😀\x00") for _ in range(rnd.randrange(8)))
        if k == 3:
            return rnd.choice([None, True, False])
        if k == 4:
            return [gen(d + 1) for _ in range(rnd.randrange(4))]
        return {f"k{rnd.randrange(9)}": gen(d + 1) for _ in range(rnd.randrange(4))}

    for _ in range(300):
        v = gen(0)
        for fmt in ("JSON", "CBOR", "MessagePack"):
            if fmt == "MessagePack" and _has_big(v):
                continue
            assert dataio.loads(dataio.dumps(v, fmt), fmt) == v, fmt
        assert dataio.loads(dataio.dumps(v), "JSON") == json.loads(json.dumps(v))


def _has_big(v):
    if isinstance(v, int) and not isinstance(v, bool):
        return not (-2 ** 63 <= v < 2 ** 64)
    if isinstance(v, list):
        return any(_has_big(x) for x in v)
    if isinstance(v, dict):
        return any(_has_big(x) for x in v.values())
    return False


def test_json_lines_and_streaming(tmp_path):
    recs = [{"i": i, "s": "x" * (i % 7)} for i in range(50000)]
    data = b"".join(dataio.dumps(r) + b"\n" for r in recs)
    assert dataio.loads(data, "JSONLines") == recs
    assert dataio.loads(data, "JSONLines", threads=1) == recs
    assert dataio.dumps(recs[:2], "JSONLines") == b'{"i":0,"s":""}\n{"i":1,"s":"x"}\n'
    assert dataio.loads(b'{"a":1}\r\n\n  \n[2]', "JSONLines") == [{"a": 1}, [2]]
    with pytest.raises(DataParseError) as ex:
        dataio.loads(b'{"a":1}\n{"a":\n', "JSONLines")
    assert ex.value.where["line"] == 2
    with pytest.raises(DataParseError):
        dataio.loads(b'{"a":1} {"b":2}\n', "JSONLines")
    p = tmp_path / "r.jsonl.gz"
    p.write_bytes(gzip.compress(data))
    assert list(dataio.stream(p, block_bytes=4096)) == recs
    assert dataio.read(p) == recs
    assert dataio.info(p)["records"] == 50000


def test_cbor_appendix_a():
    vectors = json.loads((ROOT / "tests/data/io/cbor/appendix_a.json").read_text())
    for v in vectors:
        raw = base64.b64decode(v["cbor"])
        if v["hex"] == "f818":   # simple(24) in two bytes: not well-formed under RFC 8949 (allowed by RFC 7049)
            with pytest.raises(DataParseError):
                dataio.loads(raw, "CBOR")
            continue
        got = dataio.loads(raw, "CBOR")
        if "decoded" in v:
            want = v["decoded"]
            assert got == want or (isinstance(want, float) and math.isclose(got, want)), v["hex"]
        if v.get("roundtrip"):
            assert dataio.dumps(got, "CBOR") == raw, v["hex"]


def test_cbor_exact_tags():
    v = [Fraction(1, 3), 10 ** 40, -(10 ** 40), dataio.RawNumber("1.25e-3"), 2 ** 64, -(2 ** 64) - 1]
    assert dataio.loads(dataio.dumps(v, "CBOR"), "CBOR", numbers="fraction") == \
        [Fraction(1, 3), 10 ** 40, -(10 ** 40), Fraction(1, 800), 2 ** 64, -(2 ** 64) - 1]
    assert dataio.loads(bytes.fromhex("c5822003"), "CBOR") == Fraction(3, 2)        # bigfloat 3 * 2^-1
    assert dataio.loads(bytes.fromhex("d9d9f7a0"), "CBOR") == {}                     # self-describe tag
    t = dataio.loads(bytes.fromhex("d82076687474703a2f2f7777772e6578616d706c652e636f6d"), "CBOR")
    assert t == dataio.Tagged(32, "http://www.example.com")
    assert dataio.dumps(t, "CBOR").hex() == "d82076687474703a2f2f7777772e6578616d706c652e636f6d"
    # RFC 8746 typed arrays: sint16 big endian (tag 73) and float32 little endian (tag 85)
    assert dataio.loads(bytes.fromhex("d84944ffff0002"), "CBOR") == [-1, 2]
    assert dataio.loads(bytes.fromhex("d85548" + "0000c03f" + "000020c1"), "CBOR") == [1.5, -10.0]
    assert dataio.loads(bytes.fromhex("0102"), "CBOR", sequence=True) == [1, 2]
    with pytest.raises(DataParseError):
        dataio.loads(bytes.fromhex("0102"), "CBOR")
    assert dataio.loads(bytes.fromhex("a1820102f6"), "CBOR", objects="pairs") == [([1, 2], None)]
    with pytest.raises(DataTypeError):
        dataio.loads(bytes.fromhex("a1820102f6"), "CBOR")
    assert dataio.loads(bytes.fromhex("f7"), "CBOR") is dataio.UNDEFINED or dataio.loads(bytes.fromhex("f7"), "CBOR") == dataio.UNDEFINED


def test_msgpack_types():
    cases = [0, 127, 128, 255, 256, 65535, 65536, 2 ** 32, 2 ** 64 - 1, -1, -32, -33, -128, -129, -32768, -32769,
             -2 ** 31, -2 ** 31 - 1, -2 ** 63, "", "a" * 31, "a" * 32, "a" * 255, "a" * 256, "a" * 65536, b"", b"x" * 300,
             [], list(range(15)), list(range(16)), list(range(70000)), {}, {str(i): i for i in range(16)}, 1.5, None]
    for v in cases:
        assert dataio.loads(dataio.dumps(v, "MessagePack"), "MessagePack") == v
    assert dataio.dumps(-1, "MessagePack") == b"\xff" and dataio.dumps(200, "MessagePack") == b"\xcc\xc8"
    e = dataio.Ext(-1, b"\x00\x00\x00\x01")
    assert dataio.loads(dataio.dumps(e, "MessagePack"), "MessagePack") == e
    with pytest.raises(DataTypeError):
        dataio.dumps(2 ** 70, "MessagePack")
    assert dataio.loads(dataio.dumps(2 ** 70, "MessagePack", bigints="string"), "MessagePack") == str(2 ** 70)
    with pytest.raises(DataParseError):
        dataio.loads(b"\xc1", "MessagePack")


def test_files_detection_and_info(tmp_path):
    v = {"a": [1, 2], "b": "x"}
    for name in ("d.json", "d.cbor", "d.msgpack", "d.json.gz", "d.cbor.xz"):
        p = dataio.write(tmp_path / name, v)
        assert dataio.read(p) == v
    (tmp_path / "noext").write_bytes(dataio.dumps(v, "CBOR"))
    with pytest.raises(DataFormatError):
        dataio.read(tmp_path / "noext")            # undecorated CBOR has no magic
    (tmp_path / "noext2").write_bytes(b"\xd9\xd9\xf7" + dataio.dumps(v, "CBOR"))
    assert dataio.read(tmp_path / "noext2") == v
    (tmp_path / "plain").write_bytes(b' [1, 2]')
    assert dataio.read(tmp_path / "plain") == [1, 2]
    assert dataio.info(tmp_path / "d.json") == {"format": "JSON", "bytes": 19, "compression": None, "kind": "object",
                                                "length": 2, "keys": ["a", "b"]}
    assert [f["name"] for f in dataio.formats()][:4] == ["JSON", "JSONLines", "CBOR", "MessagePack"]


def test_expressions_both_ways():
    from wolfsymb import api
    x = api.parse("x^2 + sin(y)/3")
    assert json.loads(dataio.dumps({"e": x})) == {"e": api.to_mathematica(x)}
    back = dataio.loads(dataio.dumps({"e": x}, expressions="facet"), "JSON", expressions="facet")
    assert back["e"] == x
    assert dataio.loads(dataio.dumps([x]), "JSON", expressions="text")[0] == x
    with pytest.raises(DataTypeError):
        dataio.dumps(x, expressions="error")
    assert dataio.dumps([api.parse("3/4"), api.parse("12")]) == b"[0.75,12]"


def test_script_functions(tmp_path):
    from wolfsymb.mathematica_bridge import Session
    s = Session()
    p = str(tmp_path / "t.json")
    assert s.eval(f'Export["{p}", <|"x" -> {{1, 2.5, 1/4}}, "y" -> "s"|>]')["output"] == json.dumps(p)
    assert s.eval(f'Import["{p}"]')["output"] == '{"x" -> {1, 5/2, 1/4}, "y" -> "s"}'
    assert s.eval(f'Import["{p}", "RawJSON"]')["output"] == '<|"x" -> {1, 5/2, 1/4}, "y" -> "s"|>'
    assert s.eval('ImportString["[0.1]", "JSON", "Numbers" -> "Machine"]')["output"] == "{0.1`15}"
    assert s.eval('ExportString[{"a" -> 1, "b" -> {True, Null}}, "JSON"]')["output"] == '"{\\"a\\":1,\\"b\\":[true,null]}"'
    c = str(tmp_path / "t.cbor")
    s.eval(f'Export["{c}", {{1/3, 10^30}}]')
    assert s.eval(f'Import["{c}"]')["output"] == "{1/3, 1000000000000000000000000000000}"
    r = s.eval('ImportString["[1,", "JSON"]')
    assert r["error"]["code"] == "E_IO_PARSE"
    r = s.eval('ImportString["[1]", "JSON", "Numbrs" -> "Exact"]')
    assert r["error"]["code"] == "E_USAGE"
