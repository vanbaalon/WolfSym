# Common tasks. Run `just` to list them.

default:
    @just --list

# Build and install the Python package (editable)
install:
    uv venv --allow-existing && uv pip install -e ".[test]"

# C++ and Python tests
test: install
    cmake --preset debug
    cmake --build --preset debug
    ./.build/native/debug/wolfsymb_tests
    .venv/bin/python -m pytest

# C++ tests under AddressSanitizer and UndefinedBehaviorSanitizer
asan:
    cmake --preset asan
    cmake --build --preset asan
    ASAN_OPTIONS=detect_leaks=0:detect_container_overflow=0 ./.build/native/asan/wolfsymb_tests

# Concurrency tests under ThreadSanitizer
tsan:
    cmake --preset tsan
    cmake --build --preset tsan
    ./.build/native/tsan/wolfsymb_tests "[threads]"

# Differential tests against recorded Mathematica results
differential:
    .venv/bin/python -m pytest tests/differential

# Regenerate differential cases (then run cases.wl in a Wolfram kernel)
differential-cases:
    .venv/bin/python -m tests.differential.mathematica generate

# Kernel benchmarks
bench:
    .venv/bin/python tests/benchmarks/bench_kernel.py 5

# The V1 benchmark suite against Mathematica (run suite.wl in a Wolfram kernel
# to refresh suite_mathematica.json, then `just bench-report`)
bench-suite:
    .venv/bin/python -m tests.benchmarks.suite wl
    .venv/bin/python -m tests.benchmarks.suite run

bench-report:
    .venv/bin/python -m tests.benchmarks.suite report

# Regenerate the algebra differential cases (then run algebra_cases.wl)
differential-algebra-cases:
    .venv/bin/python -m tests.differential.mathematica_algebra generate

# The function reference (docs_external/reference) and the help index (python/wolfsymb/_help.json)
docs:
    .venv/bin/python tools/build_reference.py
    .venv/bin/python tools/make_vscode_grammar.py

docs-check:
    .venv/bin/python tools/build_reference.py --check
