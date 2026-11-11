# Math layout port — integration note for the core agent

25 October 2026. User requested the Wolfbook BTL width adjustment and pagination
algorithms in WolfSymb and WFolio. Implemented; no symbolic engine rebuild or
replacement was performed.

Owned additions:
- `cpp/math_layout/`: BTL 2.2.34 port, C ABI, attribution, independent CMake target.
- `python/wolfsymb/math_layout.py`: ctypes API, thread-safe allocated results.
- `python/wolfsymb/math_layout_assets/`: same source compiled for browser workers.
- `tools/build_math_layout.py`, `tests/unit/test_math_layout.py`.
- `docs_external/math-layout-and-pagination.md` and example images.

Small shared-file integration edits (preserve these alongside your work):
- `api.latex(expr, *, page_width=None)` retains the canonical old path by default.
- Public `layout_latex` and `line_break_latex` imports appended in `__init__.py`.
- One `add_subdirectory(cpp/math_layout)` in the Python-enabled CMake block.
- Three generated-native-library ignores in `.gitignore`.

The browser module is 83 KiB, self-contained, offline and independent of Python.
The native library is separate from `_core`; the local checkout's existing
binary has not been modified. Normal wheel builds install both libraries.
Generated native binaries should not be committed.

All changes to errors.py, messages.py, diagnostics.py, objects.py, reference.py,
script.py, reference generation and neural code belong to the other ongoing
work and were left untouched. No wholesale staging, reset, rebase or commit.

Useful later integration: add optional script BUILTINS bindings and help/reference catalogue entries for the two new
presentation helpers when updating the generated registry. Their complete
signatures and examples already live in module docstrings and external docs.
No kernel, evaluator or differentiation dependency on the layout module exists.
