# Neural module document precedence

NS-2 v2.1 governs scalar scope and acceptance gates. NS-AUDIT-1 supplies the
implementation order. PG-1 is subordinate and specifies the ProofGarden data
engine as adapted by NS-AUDIT-1 §3.2. N-1 and NN-EXEC-1 remain historical in
`archive/`. The current work sequence is in
[the simplification training campaign](SIMPLIFIER_TRAINING_SPRINT.md).

The native build is optional and defaults off. Original module code remains
under this directory. The parent maintainer established the baseline commit;
module integration uses its existing guarded build/binding hooks.

Confirmed execution defaults: eight CPU workers, one FLINT thread per worker,
24 GiB MLX working set, one-hour resumable jobs and checkpoints at least every
five minutes. Initial goals are compact form and a common denominator with
factored polynomial parts. Real-input extraction is local and evaluation-only,
restricted to `/Users/k0959535/Dropbox/IntegrabilityProjects`; `.mx`, symlinks
outside that root and online-only files are excluded.

Exact kernel equality is required on every garden edge. Every admitted query
endpoint is checked independently; an additional deterministic five percent
of edges receive modular checks. Modular agreement is never a certificate.
