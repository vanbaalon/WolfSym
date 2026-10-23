# ADR-001: Kernel technology

- **Status:** accepted, 22 October 2026
- **Decision:** the kernel is C++20 on FLINT 3 (linked dynamically), with Python bindings through nanobind and a scikit-build-core build.

## Context

The first release competes on speed for series, derivatives, polynomial and rational algebra, and algebras with relations. It needs exact arithmetic over ℤ, ℚ, 𝔽ₚ and number fields, deterministic parallelism, and a Python front end usable from notebooks and by AI agents.

## Decision

- **C++20** for the expression DAG, the L0 normal form and the algorithm kernels.
- **FLINT 3** for integers, rationals, multivariate polynomials (`fmpq_mpoly`), factorisation and ball arithmetic (`arb`/`acb`). Mature scalar algebra is reused, not rewritten.
- **nanobind** for the Python module (`wolfsymb._core`); heavy kernels release the GIL.
- One immutable, hash-consed DAG per context, with sharded interning tables and atomic reference counts, so threads can build expressions concurrently.

## Consequences

- FLINT is LGPL-3.0: it must stay dynamically linked and relinkable (ADR-002).
- Specialised representations (polynomials, series, word algebras) live behind the DAG and convert in and out; the DAG is the only public representation.
- An earlier plan to compare three prototype foundations before choosing was dropped for this release, because the first release does not need tensor canonicalisation, which was the main reason for that comparison.
