# Conformance data for wolfsymb.dataio

- `jsontestsuite/`: the parsing tests of Nicolas Seriot's JSONTestSuite (https://github.com/nst/JSONTestSuite,
  MIT licence, `jsontestsuite/LICENSE`). Files `y_*` must be accepted, `n_*` rejected; `i_*` are left to the
  implementation (the decisions are listed in `tests/unit/test_dataio.py`).
- `cbor/appendix_a.json`: the examples of RFC 8949 Appendix A from https://github.com/cbor/test-vectors (the RFC
  examples; see `cbor/README.md`).
