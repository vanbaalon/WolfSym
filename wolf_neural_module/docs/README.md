# Neural module document precedence

NS-2 v2.1 governs scalar scope and acceptance gates. NS-AUDIT-1 supplies the
implementation order. PG-1 is subordinate and specifies the ProofGarden data
engine as adapted by NS-AUDIT-1 §3.2. N-1 and NN-EXEC-1 remain historical in
`archive/`. Use the [consolidated status](../reports/STATUS.md) for what works
and what remains unproved, and the [active decision plan](SIMPLIFIER_TRAINING_SPRINT.md)
for the next work. The [experiment ledger](PERFORMANCE_ROUND_19.md) and
[archived campaign](archive/SIMPLIFIER_TRAINING_SPRINT_through_round24.md)
preserve historical results and commands; their old next steps are not the
active queue. Local fitting success does not complete NS-2's acceptance gates.
The [latest repair and confirmation](PERFORMANCE_ROUND_26.md) records a passed
fitting gate, failed fresh-ranking gate and the stop decision for this recipe.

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
