# E_NO_CERTIFIED_METHOD

**Class:** `NoCertifiedMethod` (`UnsupportedDomainError`, `WolfSymbError`, `ValueError`, `Exception`)

No method certifies an enclosure here.

## Causes

- A regime outside Arb's coverage and without a bounded continuation.
- A divergent pFq (p > q + 1) evaluated without a summation prescription.

## Fixes

- `hyper_plan(...).explain()` lists the routes and why each failed.
- For a divergent series pass `summation="mb"` (Mellin-Barnes, certified for p = q + 2) or `summation="borel"` (heuristic).
- `certified=False` admits heuristic values, marked with the message W_HEURISTIC.

## Example

```python
w.hyper_eval(w.hyper([1, 1, 1], [], w.rational(1, 2)))
```

```text
NoCertifiedMethod (E_NO_CERTIFIED_METHOD): no route for hypergeometricPFQ(3, 0, 1, 1, 1, 1/2) delivers the requested evidence: arb_direct: 3F0 with p > q + 1 diverges (no value without a summation prescription, HG4); special_case: no special-case rule applies (hyper_simplify leaves a hypergeometric head); transformation: the transformation graph is for 2F1; connection_value: only for q+1Fq exactly at z = 1; unit_argument: q+1Fq with p >= 3 near z = 1 (2F1: Arb and the transformation graph); resonant_limit: resonant limits are implemented for the ordinary 2F1; asymptotic: expansions at infinity: q+1Fq and Kummer U; transport: divergent pFq (p > q + 1): the ODE has an irregular singularity at 0, no analytic germ; parameter_shifts: every anchor has the same argument z, where Arb has no certified method either (shifts do not move z); divergent_summation: a divergent series has no value without a stated summation: pass summation='mb' (Mellin-Barnes, certified for p = q + 2) or summation='borel' (heuristic) - HGE §12.7; mpmath: a divergent series has no value without a stated summation (HGE §12.7)
  hint: certified=False admits heuristic values; see hyper_plan(...).explain()
```

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
