"""Reference sources: parallel evaluation in worker processes (wolfsymb.parallel; open-items plan E1)."""

from build_reference import entry

G = ["parallel"]

GUIDE = dict(
    name="parallel",
    title="Parallel tables, sums and maps",
    summary="""
`parallelTable`, `parallelSum` and `parallelMap` split the values of their outermost iterator into chunks and
evaluate them in worker processes. Each worker restores the session's state once (bindings, user functions and
their memo tables, assumptions) and keeps it between chunks. Results come back in order, so a parallel table equals
the sequential one, and memo values a worker stores (`f[n_] := f[n] = ...`) are merged back into the session.

- Workers are separate processes (`python -m wolfsymb.parallel`), started on the first call (about a second) and
  reused; `parallel.set_workers(n)` or `WOLFSYMB_PARALLEL_WORKERS` sets their number (default min(cores, 8); 1:
  sequential).
- Inside a worker, and for fewer than two values, the forms run sequentially; inner iterators are sequential.
- An abort of the calling scope stops the workers. Printed output of a worker is lost; a script error in a worker
  is raised in the session.
- Speed: 16 polynomial expansions of 1.6 s in all take 0.37 s on 8 workers once they are started (1.3 s on the first
  call, which starts them).

From Mathematica, `ParallelTable`, `ParallelSum` and `ParallelMap` inside `WolfSymb[...]` are converted to these
forms (the first iterator of `ParallelTable` and `ParallelSum` is split over the workers, inner ones run in each
worker). `ParallelDo` stays sequential: its body works by side effects.
""",
    sections=[("Parallel forms", ["parallelTable", "parallelSum", "parallelMap", "parallel.set_workers"])],
)

ENTRIES = [
    entry("parallelTable", [("parallelTable[k : a .. b](body)", "the table of body over k, evaluated in worker "
                                                                 "processes (over a list: `parallelTable[k : list](body)`).")],
          module="wolfsymb.script",
          details=["The same values, in the same order, as `table[k : a .. b](body)`.",
                   "Memo values stored by the bodies (`setCase`, Mathematica's `f[n] = ...`) reach the session."],
          examples={"Basic examples": ["%ws\nsq(n) := expand((x + n)^3)\nparallelTable[n : 1 .. 4](sq(n))"]},
          related=["table", "parallelSum", "parallelMap"], guides=G, aliases=["ParallelTable"]),
    entry("parallelSum", [("parallelSum[k : a .. b](body)", "the sum of body over k, the terms in worker processes.")],
          module="wolfsymb.script", details=["Each worker sums its chunk; the partial sums are added in the session."],
          examples={"Basic examples": ["%ws\nparallelSum[k : 1 .. 100](k^3)"]},
          related=["sum", "parallelTable"], guides=G, aliases=["ParallelSum"]),
    entry("parallelMap", [("parallelMap(f, list)", "map(f, list) in worker processes.")], module="wolfsymb.script",
          examples={"Basic examples": ["%ws\nparallelMap(n |-> n^2 + 1, list(1, 2, 3, 4))"]},
          related=["map", "parallelTable"], guides=G, aliases=["ParallelMap"]),
    entry("parallel.set_workers", [("set_workers(n)", "the number of worker processes for later parallel forms "
                                                      "(1: sequential); restarts the pool.")],
          module="wolfsymb.parallel", setup="from wolfsymb import parallel",
          examples={"Basic examples": ["parallel.workers()"]}, related=["parallelTable"], guides=G),
]
