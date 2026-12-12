# Parallel tables, sums and maps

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

## Parallel forms

- [`parallelTable`](parallelTable.md) — the table of body over k, evaluated in worker processes (over a list: `parallelTable[k : list](body)`).
- [`parallelSum`](parallelSum.md) — the sum of body over k, the terms in worker processes.
- [`parallelMap`](parallelMap.md) — map(f, list) in worker processes.
- [`parallel.set_workers`](parallel.set_workers.md) — the number of worker processes for later parallel forms (1: sequential); restarts the pool.
