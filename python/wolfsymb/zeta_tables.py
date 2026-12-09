"""wolfsymb zeta-tables: the MZV reduction tables (one file per weight, built once per machine by the C++ kernel).

    wolfsymb zeta-tables status                  cached weights, files, sizes, the cap and the build policy
    wolfsymb zeta-tables build W [--threads N]   build (or load) every table up to weight W, with progress lines
    wolfsymb zeta-tables manifest [FILE]         write a SHA-256 manifest of the cached tables (default: in the cache)
    wolfsymb zeta-tables verify FILE             check the cached tables against a manifest (copy tables between
                                                 machines: copy the files and the manifest, then verify)

Weights above the default cap (20) need WOLFSYMB_MAX_ZETA_WEIGHT=W (at most 30). Rough costs on one machine: weight 17
about 13 min and 36 MB, 18 about 100 MB, 19 about 280 MB (the relation rows and the primes run on all threads).
"""

from __future__ import annotations

import hashlib
import json
import os
import sys
import time
from pathlib import Path

__all__ = ["main", "status", "manifest", "verify"]


def _core():
    from . import _core
    return _core


def _files(max_weight: int):
    out = []
    for w in range(10, max_weight + 1):
        path = _core().zeta_table_path(w)
        if path and Path(path).exists():
            out.append((w, Path(path)))
    return out


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def status() -> dict:
    c = _core()
    cap = c.zeta_max_weight()
    files = _files(30)
    return {"max_weight": cap, "builds_allowed": c.zeta_table_builds(),
            "cached_through": max((w for w in range(2, cap + 1) if c.zeta_tables_cached(w)), default=0),
            "files": {w: {"path": str(p), "bytes": p.stat().st_size} for w, p in files}}


def manifest(target: str | None = None) -> Path:
    files = _files(30)
    if not files:
        raise SystemExit("no cached tables (weights >= 10) to list")
    data = {"format": "wolfsymb-zeta-tables-1", "tables": {str(w): {"file": p.name, "bytes": p.stat().st_size,
                                                                     "sha256": _sha256(p)} for w, p in files}}
    out = Path(target) if target else files[0][1].parent / "zeta-tables-manifest.json"
    out.write_text(json.dumps(data, indent=1))
    return out


def verify(path: str) -> list:
    """[(weight, problem)] for every table of the manifest that is missing or differs."""
    data = json.loads(Path(path).read_text())
    problems = []
    for w, entry in sorted(data["tables"].items(), key=lambda kv: int(kv[0])):
        p = _core().zeta_table_path(int(w))
        if not p or not Path(p).exists():
            problems.append((int(w), "missing"))
        elif _sha256(Path(p)) != entry["sha256"]:
            problems.append((int(w), "checksum differs"))
    return problems


def main(argv) -> int:
    if not argv or argv[0] in ("-h", "--help"):
        print(__doc__)
        return 0
    cmd, rest = argv[0], argv[1:]
    if cmd == "status":
        print(json.dumps(status(), indent=1))
        return 0
    if cmd == "build":
        if not rest:
            print("usage: wolfsymb zeta-tables build W [--threads N]", file=sys.stderr)
            return 2
        w = int(rest[0])
        if "--threads" in rest:
            from . import api
            api.set_threads(int(rest[rest.index("--threads") + 1]))
        os.environ.setdefault("WOLFSYMB_PROGRESS", "2")
        c = _core()
        if w > c.zeta_max_weight():
            c.set_zeta_max_weight(w)
        c.set_zeta_table_builds(True)
        t0 = time.perf_counter()
        c.zeta_generators(w, 1)
        print(f"MZV tables through weight {w} ready ({time.perf_counter() - t0:.1f} s)")
        return 0
    if cmd == "manifest":
        print(manifest(rest[0] if rest else None))
        return 0
    if cmd == "verify":
        if not rest:
            print("usage: wolfsymb zeta-tables verify MANIFEST", file=sys.stderr)
            return 2
        problems = verify(rest[0])
        for w, why in problems:
            print(f"weight {w}: {why}")
        print("ok" if not problems else f"{len(problems)} problem(s)")
        return 0 if not problems else 1
    print(f"unknown zeta-tables command {cmd!r}", file=sys.stderr)
    return 2
