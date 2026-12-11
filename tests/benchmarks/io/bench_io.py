"""Benchmarks of wolfsymb.dataio (data-io-plan IO0): read and write speed against the Python standard library.

    .venv/bin/python tests/benchmarks/io/bench_io.py [--mb 100] [--mathematica]

Cases: a numeric array (floats), the same into numpy, records (objects with strings and numbers), JSON Lines (with
threads), CBOR and MessagePack (IO1); CSV numeric and mixed, NPY, Matrix Market, WXF (IO2, IO3). MB/s are of the
encoded size; --mathematica also times Import in a headless Wolfram kernel (wolframscript) on the same files.
"""

import argparse
import json
import os
import random
import subprocess
import sys
import tempfile
import time

from wolfsymb import dataio


def best(fn, repeat=3):
    t = float("inf")
    out = None
    for _ in range(repeat):
        t0 = time.perf_counter()
        out = fn()
        t = min(t, time.perf_counter() - t0)
    return t, out


def _csv_write(recs):
    import csv
    import io
    out = io.StringIO()
    w = csv.DictWriter(out, fieldnames=list(recs[0]))
    w.writeheader()
    w.writerows(recs)
    return out.getvalue().encode()


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--mb", type=float, default=50)
    ap.add_argument("--mathematica", action="store_true")
    a = ap.parse_args(argv)
    rnd = random.Random(1)
    n = int(a.mb * 1e6 / 20)
    floats = [rnd.uniform(-1e3, 1e3) for _ in range(n)]
    records = [{"id": i, "name": f"item{i}", "value": rnd.random(), "tags": ["a", "b"], "ok": i % 2 == 0}
               for i in range(n // 6)]
    rows = []

    def case(name, data_bytes, ours, ref, ref_name):
        t1, _ = best(ours)
        t2, _ = best(ref) if ref else (float("nan"), None)
        mb = len(data_bytes) / 1e6
        rows.append((name, mb, mb / t1, mb / t2 if ref else float("nan"), ref_name))

    jf = json.dumps(floats).encode()
    jr = json.dumps(records).encode()
    jl = b"\n".join(json.dumps(r).encode() for r in records) + b"\n"
    case("JSON floats read", jf, lambda: dataio.loads(jf, "JSON"), lambda: json.loads(jf), "json.loads")
    case("JSON floats -> numpy", jf, lambda: dataio.loads(jf, "JSON", arrays="numpy"),
         lambda: __import__("numpy").array(json.loads(jf)), "json+numpy")
    case("JSON floats exact read", jf, lambda: dataio.loads(jf, "JSON", numbers="fraction"), None, "")
    case("JSON records read", jr, lambda: dataio.loads(jr, "JSON"), lambda: json.loads(jr), "json.loads")
    case("JSON Lines read (threads)", jl, lambda: dataio.loads(jl, "JSONLines"),
         lambda: [json.loads(x) for x in jl.splitlines()], "json per line")
    case("JSON floats write", jf, lambda: dataio.dumps(floats), lambda: json.dumps(floats).encode(), "json.dumps")
    case("JSON records write", jr, lambda: dataio.dumps(records), lambda: json.dumps(records).encode(), "json.dumps")
    cb = dataio.dumps(records, "CBOR")
    mp = dataio.dumps(records, "MessagePack")
    case("CBOR records read", cb, lambda: dataio.loads(cb, "CBOR"), None, "")
    case("CBOR records write", cb, lambda: dataio.dumps(records, "CBOR"), None, "")
    case("MessagePack records read", mp, lambda: dataio.loads(mp, "MessagePack"), None, "")
    case("MessagePack records write", mp, lambda: dataio.dumps(records, "MessagePack"), None, "")

    # ---------------------------------------------------------------- IO2 / IO3
    import io as _io
    import numpy as np
    mat = np.random.default_rng(2).normal(size=(max(n // 10, 10), 10))
    buf = _io.StringIO()
    np.savetxt(buf, mat, delimiter=",", fmt="%.17g")
    cn = buf.getvalue().encode()
    case("CSV numeric -> numpy (threads)", cn, lambda: dataio.loads(cn, "CSV", output="array", arrays="numpy"),
         lambda: np.loadtxt(_io.BytesIO(cn), delimiter=","), "np.loadtxt")
    case("CSV numeric -> numpy (1 thread)", cn,
         lambda: dataio.loads(cn, "CSV", output="array", arrays="numpy", threads=1), None, "")
    import csv as _csv
    flat = [{k: v for k, v in r.items() if k != "tags"} for r in records[: len(records) // 2]]   # table cells
    mixed = dataio.dumps(flat, "CSV")
    case("CSV records read (typed)", mixed, lambda: dataio.loads(mixed, "CSV", output="records"),
         lambda: list(_csv.DictReader(_io.StringIO(mixed.decode()))), "csv.DictReader (text only)")
    case("CSV records write", mixed, lambda: dataio.dumps(flat, "CSV"), lambda: _csv_write(flat), "csv.DictWriter")
    case("CSV numeric write", cn, lambda: dataio.dumps(mat, "CSV"),
         lambda: np.savetxt(_io.BytesIO(), mat, delimiter=","), "np.savetxt")
    npy = dataio.dumps(mat, "NPY")
    case("NPY read", npy, lambda: dataio.loads(npy, "NPY"), lambda: np.load(_io.BytesIO(npy)), "np.load")
    try:
        import scipy.io as sio
        import scipy.sparse as sp
        sm = sp.random(20000, 20000, density=max(a.mb * 1e6 / 30 / 4e8, 1e-6), format="coo", random_state=3)
        mb = _io.BytesIO()
        sio.mmwrite(mb, sm)
        mtx = mb.getvalue()
        case("MatrixMarket read", mtx, lambda: dataio.loads(mtx, "MatrixMarket", sparse="scipy"),
             lambda: sio.mmread(_io.BytesIO(mtx)), "scipy.io.mmread")
    except ImportError:
        pass
    wx = dataio.dumps(mat, "WXF")
    case("WXF packed array read", wx, lambda: dataio.loads(wx, "WXF"), None, "")
    wr = dataio.dumps(records[: len(records) // 4], "WXF")
    case("WXF records read", wr, lambda: dataio.loads(wr, "WXF"), None, "")
    case("WXF records write", wr, lambda: dataio.dumps(records[: len(records) // 4], "WXF"), None, "")

    if a.mathematica:
        exe = "/Applications/Wolfram 2.app/Contents/MacOS/wolframscript"
        with tempfile.TemporaryDirectory() as d:
            for name, data, fmt in (("JSON floats read", jf, "RawJSON"), ("JSON records read", jr, "RawJSON"),
                                    ("CSV numeric read", cn, "CSV"), ("WXF packed array read", wx, "WXF")):
                p = os.path.join(d, "x." + fmt.lower())
                open(p, "wb").write(data)
                code = (f'Print[First[AbsoluteTiming[Import["{p}", "{fmt}"];]]]' if fmt != "WXF" else
                        f'Print[First[AbsoluteTiming[BinaryDeserialize[ReadByteArray["{p}"]];]]]')
                out = subprocess.run([exe, "-code", code], capture_output=True, text=True, timeout=3600).stdout
                try:
                    secs = next(float(x) for x in out.split() if x.replace(".", "", 1).isdigit())
                    rows.append((name + " (Mathematica Import)", len(data) / 1e6, len(data) / 1e6 / secs,
                                 float("nan"), "Mathematica"))
                except (ValueError, StopIteration):
                    print("Mathematica timing failed:", out[-200:], file=sys.stderr)

    print(f"{'case':38s} {'MB':>8s} {'MB/s':>9s} {'ref MB/s':>9s}  reference")
    for name, mb, ours, ref, rn in rows:
        print(f"{name:38s} {mb:8.1f} {ours:9.1f} {ref:9.1f}  {rn}")


if __name__ == "__main__":
    main()
