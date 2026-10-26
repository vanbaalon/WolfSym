"""Ordinary Expr lists versus explicitly unpacked Mathematica arrays.

Uses the frozen dot corpus; keeps compact products only as input to normal().
No printing, hashing or storage inspection occurs in timed calls.
"""
import argparse
import gc
import hashlib
import json
from pathlib import Path
import statistics
import subprocess
import sys
import time
import physics_stage3 as base
import physics_stage3_dot as dot

HERE=Path(__file__).resolve().parent
INPUT=dot.INPUT
OUTPUT=HERE/'physics_stage3_normal_after.json'


def discarded(fn):
    # Deliberately retain no output, including during first-call/calibration.
    start=time.perf_counter();fn();first=time.perf_counter()-start
    reps=1
    while True:
        start=time.perf_counter()
        for _ in range(reps):fn()
        if time.perf_counter()-start>=.05 or reps>=100:break
        reps=min(100,reps*2)
    samples=[]
    for _ in range(5):
        start=time.perf_counter()
        for _ in range(reps):fn()
        samples.append((time.perf_counter()-start)/reps)
    return dict(first_seconds=first,samples_seconds=samples,median_seconds=statistics.median(samples),batch_repetitions=reps)


def worker(c):
    import wolfsymb as w
    w.set_threads(4);_,a,b=base.load_case(c)
    p=w.matrix_dot(w.packed_matrix(a),w.packed_matrix(b))
    cold=discarded(lambda:w.normal(p))
    warm,held=dot.measure(lambda:w.normal(p))
    timed,value=dot.measure(lambda:w.matrix_dot(a,b,compact=False))
    assert isinstance(value,list) and all(isinstance(x,w.Expr) for row in value for x in row)
    full=dot.signature(value,c,a,b);normal_full=dot.signature(held,c,a,b)
    assert full==normal_full
    flat=[v for row in value for v in row]
    stats=w._core.interning_stats(flat[0].context)
    return dict(id=c['id'],list_dot=timed,normal_with_retained_output=warm,
                normal_without_retained_output=cold,**full,
                storage=dict(entries=len(flat),unique_values=len(set(flat)),python_wrappers=len({id(x) for x in flat}),wrapper_shallow_bytes=sys.getsizeof(flat[0]),interning=stats))


def metadata(results):
    from wolfsymb import _core
    paths=['cpp/expr/number.cpp','cpp/expr/integer_table.hpp','cpp/expr/context.cpp','cpp/expr/build.cpp','cpp/expr/expr.hpp','bindings/matrices.hpp','bindings/packed_matrix.hpp','bindings/residue_product.hpp','bindings/algebra.cpp','python/wolfsymb/matrices.py']
    return dict(schema='wolfsymb-normal-benchmark/1',input_sha256=base.sha(INPUT),runner_sha256=base.sha(__file__),extension_sha256=base.sha(_core.__file__),threads=4,
                source_sha256={p:base.sha(base.ROOT/p) for p in paths},results=results)


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('action',choices=['run','worker','compare']);parser.add_argument('--case',type=int);args=parser.parse_args()
    cases=[c for c in json.loads(INPUT.read_text())['cases'] if c['op']=='dot']
    if args.action=='worker':print(json.dumps(worker(cases[args.case])));return
    if args.action=='run':
        results=[]
        for i,c in enumerate(cases):
            proc=subprocess.run([sys.executable,__file__,'worker','--case',str(i)],capture_output=True,text=True,timeout=300)
            if proc.returncode:raise RuntimeError(proc.stderr)
            r=json.loads(proc.stdout);results.append(r);OUTPUT.write_text(json.dumps(metadata(results),indent=2)+'\n')
            print(c['id'],{k:round(1000*r[k]['median_seconds'],3) for k in ['list_dot','normal_with_retained_output','normal_without_retained_output']},flush=True)
        return
    ours=json.loads(OUTPUT.read_text());mma=json.loads((HERE/'physics_stage3_normal_mathematica.json').read_text())
    assert ours['input_sha256']==mma['input_sha256']
    assert len(ours['results'])==len(mma['results'])==len(cases)
    prior={r['id']:r for r in json.loads(dot.OURS.read_text())['results']}
    rows=[]
    for a,b in zip(ours['results'],mma['results']):
        assert a['id']==b['id']
        valid=a['valid'] and b['valid'] and a['signature_sha256']==b['signature_sha256'] and a['signature_count']==b['signature_count']
        r=dict(id=a['id'],valid=bool(valid),previous_ws_list_ms=1000*prior[a['id']]['list_api']['median_seconds'],
               ws_list_ms=1000*a['list_dot']['median_seconds'],mma_default_ms=1000*b['dot_default']['median_seconds'],
               mma_unpacked_ms=1000*b['dot_unpacked']['median_seconds'],mma_default_packed=b['default_packed'],
               ws_normal_ms=1000*a['normal_with_retained_output']['median_seconds'],ws_normal_discarded_ms=1000*a['normal_without_retained_output']['median_seconds'],
               mma_unpack_ms=1000*b['unpack_existing']['median_seconds'] if b['unpack_existing'] else None)
        rows.append(r);print(r)
    (HERE/'physics_stage3_normal_comparison.json').write_text(json.dumps(rows,indent=2)+'\n')
    assert all(r['valid'] for r in rows)

if __name__=='__main__':main()
