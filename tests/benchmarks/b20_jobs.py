"""B20 (PLAN-V4 §11): progress and checkpoint overhead of jobs (open-items plan track C).

    .venv/bin/python tests/benchmarks/b20_jobs.py [--json out.json]

The same script runs (1) in a plain interpreter and (2) as a job (detached worker: events, state file, a checkpoint
after every statement, the watchdog every 0.1 s). Reported: wall time of the statements in both, the job's
startup (worker process and imports), the overhead per statement, the checkpoint size, and the time to resume a
job from its checkpoint (a new worker restoring the bindings). Best of three. A temporary WOLFSYMB_HOME is used.
"""

from __future__ import annotations

import argparse
import io
import json
import os
import tempfile
import time

CASES = {
    "many_small": "\n".join(f"s{k} := expand((x + y + {k})^6)" for k in range(200)),
    "few_large": "\n".join(f"b{k} := expand(({' + '.join(f'a{i}' for i in range(60))} + {k})^3)" for k in range(4)),
}


def direct(script):
    from wolfsymb.script import Interpreter
    it = Interpreter(io.StringIO(), keep_going=True)
    t = time.perf_counter()
    it.run(script, "<b20>")
    return time.perf_counter() - t


def as_job(script):
    from wolfsymb import jobs
    t = time.perf_counter()
    j = jobs.submit(script)
    st = jobs.wait(j["job"], 600)
    wall = time.perf_counter() - t
    assert st["state"] == "succeeded", st
    res = jobs.result(j["job"])
    stmt = sum(v["seconds"] for v in res["values"])
    ck = os.path.getsize(os.path.join(jobs._job_path(j["job"]), "checkpoint.pkl"))
    first = jobs.events(j["job"], mode="stream")["events"][0]
    return wall, stmt, ck, j["job"], first


def resume_time(job):
    from wolfsymb import jobs
    # a completed job resumed from its checkpoint: a fresh worker restores the bindings and finds nothing left
    path = jobs._job_path(job)
    st = jobs._read_json(os.path.join(path, "state.json"))
    st["state"] = "failed"
    st["resumable"] = True
    jobs._write_json(os.path.join(path, "state.json"), st)
    t = time.perf_counter()
    jobs.resume(job)
    jobs.wait(job, 600)
    return time.perf_counter() - t


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json")
    a = ap.parse_args()
    os.environ["WOLFSYMB_HOME"] = tempfile.mkdtemp(prefix="b20-")
    from wolfsymb.script import _statements
    out = {}
    for name, script in CASES.items():
        n = len(list(_statements(script)))
        d = min(direct(script) for _ in range(3))
        runs = [as_job(script) for _ in range(3)]
        wall, stmt, ck, job, _ = min(runs, key=lambda r: r[0])
        r = min(resume_time(job) for _ in range(1))
        out[name] = {"statements": n, "direct_s": round(d, 3), "job_wall_s": round(wall, 3),
                     "job_statements_s": round(stmt, 3), "overhead_per_statement_ms": round((wall - d) / n * 1e3, 2),
                     "checkpoint_bytes": ck, "resume_s": round(r, 3)}
        print(name, json.dumps(out[name]))
    if a.json:
        with open(a.json, "w") as fh:
            json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
