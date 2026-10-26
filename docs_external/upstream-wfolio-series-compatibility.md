# WFolio integration note — 26 October 2026

Implemented a narrow change in `python/wolfsymb/script.py` at `_sp_series`:
ordinary positional calls `series(f, x[, a[, n]])` delegate to `api.series`,
alongside the existing binder form. This fixes reference examples pasted into
WolfSymb notebook cells. No native algorithms or C++ bindings changed. Existing
unrelated script changes were retained.

`tests/unit/test_script_series_calls.py` covers parity with the native Python
API, defaults, shifted points, infinity, rational orders and invalid arity.
The series reference source and its generated page/runtime index record now
state which forms belong to scripts and which keyword options require Python.
Only the series record was regenerated, preserving other reference records.

WFolio's shared transport now uses native `Series.to_text("latex")` for both
notebook and Help output, keeping the remainder and prefactor. SeriesSum parts
use the same native projection. Series remains display-only across process
boundaries; no lossy conversion to a truncated polynomial was introduced.
