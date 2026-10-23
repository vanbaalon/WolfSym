# Upstream integration ledger (NS-007)

Updated 23 October 2026. This is a local ledger; nothing was sent externally.
The parent baseline exists at `5d480f72348aa778926783462fedf16eb5c9d059`.
The current ON/OFF validation additionally archives maintainer commit
`943decbc8265f60f9d2261986c7f5f3dcd0ebf49`; both modes pass its 161 Python
regressions. Concurrent changes in the main checkout are outside that snapshot.
The newer archived `f0c4765` parent also passes the ON/OFF no-model integration:
163 parent regressions per mode and 65 native CTest cases, with the current
module's 205 tests passing ON (184 passing / 21 skipped OFF). See
`reports/parent_integration_f0.json` for commands and wheel/source hashes.

| Contract | State | Module use |
|---|---|---|
| Optional native CMake hook, OFF by default | Landed in d39e02f | Static runtime; separate nanobind source compiled into the existing extension |
| Public statistics, polynomial information, structural digest and modular evaluation | Landed in 02c0f88 | Capability-checked facade; legacy raw-CBOR IDs preserved |
| factor_terms, merge_terms, collect, apart, fraction and predicates | Landed in 02c0f88 | Versioned v2 action catalogue and hard-form goal |
| Cooperative deadlines | Landed in 02c0f88 | Monotonic search limits; scoped operation deadlines; FLINT calls may still overrun |
| Parent simplify strategy hook | Landed in 5d480f7 | Available upstream; research module remains separately selected |
| Native inference / Accelerate | Module Phase E pending | No ML framework dependency added to the kernel |

Remaining requests/evidence:

- A research text caused a parser subprocess to exit with SIGSEGV; its format
  and support status still need diagnosis.
  Static extraction now isolates parsing with CPU/wall limits and records local
  rejection provenance. A minimal non-private reproducer and upstream parser
  hardening remain to be established; no research expression is copied here.
- Hard interruption of a single long FLINT call is still unavailable. Reports
  must retain overruns rather than restart a solver allowance.
- Domain conditions lost during upstream L0 construction cannot be recovered
  by the module. Production domain-policy agreement remains open.

`NB_STATIC` does not by itself prohibit inter-extension type sharing: compatible
nanobind extensions share their registry by default. The integrated binding
choice preserves one kernel/interner and avoids duplicate mathematical state.
See NS-AUDIT-1 §8.2 for the corrected rationale.
