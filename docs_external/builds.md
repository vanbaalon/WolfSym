# Builds

Requirements: a C++20 compiler, CMake ≥ 3.24, FLINT 3 (`brew install flint`) and Python ≥ 3.10. All build
output goes to the ignored `.build/` directory; avoid creating new `build-*` directories in the repository root.

## Python package

```sh
uv venv && uv pip install -e ".[test]"    # builds the nanobind module wolfsymb._core (also: just install)
.venv/bin/python -m pytest                 # Python tests
```

The editable build tree is `.build/python/<wheel-tag>`. Optional extras: `viz-export` (CairoSVG, for PDF/PNG
figure export). The neural runtime is built into the kernel with
`uv pip install -e . -C cmake.define.WOLFSYMB_WITH_NEURAL=ON` (see [search tools](search_tools.md#building-the-neural-runtime-into-the-kernel)).

## C++ kernel and tests

```sh
cmake --preset release
cmake --build --preset release
ctest --preset release
```

The presets `release`, `debug`, `neural`, `asan`, `tsan` and `librarylink` build in `.build/native/<preset>`.
`neural` enables the optional native runtime and its tests. Builds use eight compiler workers by default; add
`--parallel 2` to the build command to lower that.

`just` lists the common tasks:

| Recipe | What it does |
|---|---|
| `just install` | the editable Python install |
| `just test` | debug C++ build and tests, then the Python tests |
| `just asan`, `just tsan` | C++ tests under Address/UndefinedBehavior and Thread sanitizers |
| `just differential` | differential tests against recorded Mathematica results |
| `just bench`, `just bench-suite`, `just bench-report` | kernel benchmarks and the suite against Mathematica ([benchmarks](benchmarks.md)) |
| `just docs`, `just docs-check` | regenerate (or only check) the reference and help index, see below |

## Mathematica LibraryLink

```sh
cmake --preset librarylink
cmake --build --preset librarylink --target wolfsymb_librarylink
```

This builds `WolfSymbLink`, which `mathematica/WolfSymb.wl` loads for `WSSeries`, `WSLimit`, ... and
`WolfSymbRun` (Wolfram Library headers must be available). The package looks in `.build/native/librarylink`
first, then in the archived `.build/legacy/build-rel` and `build-rel` locations. The W-functions themselves
need only the Python package ([WolfSymb in Mathematica](mathematica.md)).

## Generated documentation and tables

| Command | Writes |
|---|---|
| `.venv/bin/python tools/build_reference.py` | the reference pages `docs_external/reference/*.md`, the error pages `docs_external/errors/*.md`, the help index `python/wolfsymb/_help.json` and the agent digest `docs_external/llms.txt`; every example is run (add `--check` to only run them) |
| `.venv/bin/python tools/make_vscode_grammar.py` | the VS Code extension's grammar and builtin data (`tools/vscode-ws`) |
| `.venv/bin/python tools/make_mathematica_package.py` | the W-function table in `mathematica/WolfSymb.wl` and the translation table in `docs_external/mathematica.md` (`--check` to compare) |

The sources are `docs_external/reference/source/*.py` (one record per function) and the error registry
`wolfsymb.diagnostics.ERRORS`; edit those, not the generated files. `tests/unit/test_reference_docs.py`,
`tests/unit/test_help.py` and `tests/unit/test_docs_links.py` check the examples, the coverage and the links.
`test_docs_links.py` also runs every ```` ```python ```` and ```` ```ws ```` block of README.md and the guides in
`docs_external/` (one namespace per page, in order); a block that is not meant to run carries
`<!-- doc-example: skip (reason) -->` on the line before its fence. Run one page with
`.venv/bin/python -m pytest tests/unit/test_docs_links.py -k user_guide`.

## An external build location

`.build` can be a symbolic link to a directory outside the source tree (for example outside a synced folder).
Choose a unique directory per checkout and link it before configuring or installing:

```sh
mkdir -p "$HOME/Library/Caches/WolfSymb/my-checkout"
ln -s "$HOME/Library/Caches/WolfSymb/my-checkout" .build
```

The link is local configuration and is not committed; on a fresh checkout `.build` is an ordinary ignored
directory. This cache is convenient local storage, not a backup: keep unique worktree changes in Git before
clearing it.

## Preserved builds from 2026-10-24

On the maintainer's machine the 38 former root-level build directories were moved, without deleting their
contents, to `.build/legacy/<original-name>` (wheels, staged packages, logs, source snapshots and two Git
worktrees, moved with Git so their uncommitted changes survive; 8,582 files and 3,049,650,259 bytes, checksums
verified). The local `.build/relocation.json` records every old and new path, file counts, aggregate
checksums, worktree status and the repaired editable finder.

Historical reports keep their original paths and hashes as provenance: their top-level `build...` paths now
correspond to `.build/legacy/build...`, and saved commands may need the same translation. Legacy CMake
caches and generated test files contain their original absolute paths and are kept as archives rather than
rewritten; configure a fresh preset build before rebuilding or running CTest. For example, the qualified
neural package is selected with:

```sh
PYTHONPATH=".build/legacy/build-neural-round3-packages/on-final:wolf_neural_module/src:.build/legacy/build-neural-priorities-dependencies" \
  wolf_neural_module/local/venv/bin/python -m pytest wolf_neural_module/tests
```

Its corresponding OFF package is under `.build/legacy/build-neural-round3-packages/off-final`.
