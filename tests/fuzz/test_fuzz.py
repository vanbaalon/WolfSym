"""Parsers and the decoder are attack surfaces (PLAN-V4 §13): random input must
only ever raise WolfSymbError subclasses, never crash or raise anything else."""

from hypothesis import given, settings
from hypothesis import strategies as st

import wolfsymb as ws
from wolfsymb.errors import WolfSymbError

settings.register_profile("fuzz", max_examples=1500, deadline=None, derandomize=True)

# Parsing declares unknown functions in its context, so fuzzing uses its own
# context and never pollutes the default one.
FUZZ = ws.context(purpose="fuzz")

FACET_ALPHABET = "xyzfg0123456789+-*/^()[]{},:;|=<>.@#?_\\\"' \nIpi"
MMA_ALPHABET = "xyzfSinE0123456789+-*/^()[]{},.`$\" \n(*)"

facet_text = st.text(alphabet=FACET_ALPHABET, max_size=60)
mma_text = st.text(alphabet=MMA_ALPHABET, max_size=60)


def _try(fn, *args):
    try:
        fn(*args)
    except WolfSymbError:
        pass


@settings(settings.get_profile("fuzz"))
@given(facet_text)
def test_facet_parsers_fail_safely(text):
    for dialect in ("surface", "strict", "core", "object"):
        _try(lambda: ws.parse(text, dialect, context=FUZZ))


@settings(settings.get_profile("fuzz"))
@given(mma_text)
def test_mathematica_parser_fails_safely(text):
    _try(lambda: ws.from_mathematica(text, context=FUZZ))


@settings(settings.get_profile("fuzz"))
@given(st.binary(max_size=200))
def test_decoder_fails_safely(data):
    _try(lambda: ws.deserialize(data, context=FUZZ))


@settings(settings.get_profile("fuzz"))
@given(st.binary(max_size=40), st.integers(0, 400))
def test_decoder_rejects_mutations(noise, position):
    x, y = ws.symbols("x y")
    data = bytearray(ws.serialize((x + 1) ** 3 * ws.sin(y) - ws.rational(5, 7)))
    position %= len(data)
    data[position:position + len(noise)] = noise
    _try(lambda: ws.deserialize(bytes(data), context=FUZZ))


def test_deep_nesting_is_rejected_not_crashing():
    for text in ("(" * 100000 + "x" + ")" * 100000, "-" * 100000 + "x", "sin(" * 50000 + "x" + ")" * 50000):
        _try(lambda: ws.parse(text, context=FUZZ))
    _try(lambda: ws.parse("[" * 100000, "object", context=FUZZ))
    _try(lambda: ws.from_mathematica("f[" * 100000 + "x" + "]" * 100000, context=FUZZ))


# ---------------------------------------------------------------- data I/O parsers (data-io plan IO2, IO3)

_CELL = st.text(alphabet=st.sampled_from(list('ab ,"\n\r\t;x1é')), max_size=8)


@settings(max_examples=400, deadline=None)
@given(st.lists(st.lists(_CELL, min_size=1, max_size=5), min_size=1, max_size=6))
def test_csv_round_trip_of_text_tables(rows):
    """Any table of strings survives writing and reading back as text (quoting of delimiters, quotes, CR and LF)."""
    from wolfsymb import dataio
    width = max(len(r) for r in rows)
    rows = [r + [""] * (width - len(r)) for r in rows]
    if all(all(c == "" for c in r) for r in rows):
        return                                    # blank lines are skipped by design
    data = dataio.dumps(rows, "CSV", newline="\r\n")
    back = dataio.loads(data, "CSV", types="string", header=False, skip_blank=False)
    assert back == rows


@settings(max_examples=500, deadline=None)
@given(st.binary(max_size=200))
def test_data_parsers_never_crash(blob):
    """Random bytes: every reader returns a value or raises a WolfSymb error, never crashes or hangs."""
    from wolfsymb import dataio
    from wolfsymb.errors import WolfSymbError
    for fmt in ("CSV", "TSV", "Table", "MatrixMarket", "WXF", "NPY", "NPZ"):
        for b in (blob, b"8C:" + blob, b"\x93NUMPY\x01\x00" + blob, b"%%MatrixMarket matrix " + blob):
            try:
                dataio.loads(b, fmt)
            except WolfSymbError:
                pass


@settings(max_examples=300, deadline=None)
@given(st.recursive(st.one_of(st.integers(), st.floats(allow_nan=False), st.text(max_size=5), st.booleans(),
                              st.none()),
                    lambda inner: st.one_of(st.lists(inner, max_size=4),
                                            st.dictionaries(st.text(max_size=3), inner, max_size=3)),
                    max_leaves=12))
def test_wxf_round_trip_of_data(v):
    from wolfsymb import dataio
    assert dataio.loads(dataio.dumps(v, "WXF"), "WXF", arrays="list") == v
