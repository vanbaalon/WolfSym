"""Dot and small parameter solve: unchanged list API versus explicit resident storage.

Inputs/packing outside warm timing, packing/first-call costs separately reported.
No result caches. Each output is compared in full with Mathematica through SHA256.
Generate WL here, evaluate it via Wolfbook, then run compare.
"""
import argparse
import hashlib
import json
import platform
import random
import statistics
import subprocess
import sys
import time
from pathlib import Path

import physics_stage3 as base
HERE=Path(__file__).resolve().parent
INPUT=HERE/'physics_stage3_dot_inputs.json'
OURS=HERE/'physics_stage3_dot_after.json'
MMA=HERE/'physics_stage3_dot_mathematica.json'


def generate():
    cases=[c for c in json.loads(base.INPUT.read_text())['cases'] if c['id'] in ('dot-48','parameter-solve-4')]
    cases += [c for c in json.loads((HERE/'physics_stage3_scale_inputs.json').read_text())['cases'] if c['op']=='dot']
    rng=random.Random(20261028)
    def matrix(n,bits):return [[rng.randrange(-(1<<bits),1<<bits) for _ in range(n)] for _ in range(n)]
    cases.append(dict(id='dot-1024',op='dot',A=matrix(1024,10),B=matrix(1024,10)))
    for n in (128,256):cases.append(dict(id=f'dot-{n}-40bit',op='dot',A=matrix(n,40),B=matrix(n,40)))
    cases.append(dict(id='dot-32-170bit',op='dot',A=[[str(x) for x in r] for r in matrix(32,170)],B=[[str(x) for x in r] for r in matrix(32,170)]))
    cases.append(dict(id='dot-32-rational',op='dot',A=[[f'{x}/7' for x in r] for r in matrix(32,8)],B=[[f'{x}/11' for x in r] for r in matrix(32,8)]))
    cases.append(dict(id='chain-128',op='chain',A=matrix(128,12),B=matrix(128,12)))
    INPUT.write_text(json.dumps(dict(seed=20261028,cases=cases),separators=(',',':'))+'\n')
    wl=(HERE/'physics_stage3_scale.wl').read_text().replace('physics_stage3_scale_inputs.json',INPUT.name).replace('physics_stage3_scale_mathematica.json',MMA.name).replace('physics_stage3_scale_signature.tmp','physics_stage3_dot_signature.tmp')
    wl=wl.replace('"dot", fn=Function[Null,a.b],','"dot", fn=Function[Null,a.b],\n     "chain", fn=Function[Null,(a.b).a],')
    (HERE/'physics_stage3_dot.wl').write_text(wl)


def measure(fn):
    start=time.perf_counter();value=fn();first=time.perf_counter()-start
    reps=1
    while True:
        start=time.perf_counter()
        for _ in range(reps):fn()
        if time.perf_counter()-start>=.05 or reps>=100:break
        reps=min(100,2*reps)
    samples=[]
    for _ in range(5):
        start=time.perf_counter()
        for _ in range(reps):fn()
        samples.append((time.perf_counter()-start)/reps)
    return dict(first_seconds=first,median_seconds=statistics.median(samples),samples_seconds=samples,batch_repetitions=reps),value


def signature(value,c,A,B):
    if c['op']=='solve':valid,strings=base.validate(c,value,A,B)
    else:valid,strings=True,[str(v) for row in value for v in row]
    return dict(valid=valid,signature_sha256=hashlib.sha256(('\n'.join(strings)+'\n').encode()).hexdigest(),signature_count=len(strings))


def worker(c):
    import wolfsymb as w
    w.set_threads(4)
    fn,A,B=base.load_case({**c,'op':'dot' if c['op']=='chain' else c['op']})
    if c['op']=='dot':fn=lambda:w.matrix_dot(A,B,compact=False)
    if c['op']=='chain':fn=lambda:w.matrix_dot(w.matrix_dot(A,B,compact=False),A,compact=False)
    timing,value=measure(fn)
    result=dict(id=c['id'],list_api={**timing,**signature(value,c,A,B)})
    if c['op']=='solve':return result
    af=(lambda:w.matrix_dot(w.matrix_dot(A,B),A)) if c['op']=='chain' else lambda:w.matrix_dot(A,B)
    timing,auto=measure(af)
    result['auto_api']={**timing,**signature(w.normal(auto),c,A,B),'storage':'packed' if isinstance(auto,w.PackedMatrix) else 'list'}
    start=time.perf_counter();pa,pb=w.packed_matrix(A),w.packed_matrix(B);setup=time.perf_counter()-start
    pf=(lambda:w.matrix_dot(w.matrix_dot(pa,pb),pa)) if c['op']=='chain' else lambda:w.matrix_dot(pa,pb)
    timing,value=measure(pf)
    result['packed_api']={**timing,**signature(value.normal(),c,A,B), 'packing_setup_seconds':setup,'backend':value.backend}
    materialized,_=measure(lambda:pf().normal())
    result['packed_with_normal']=materialized
    if c['op']=='dot':
        phases=[]
        for _ in range(5):
            p=w._core.matrix_dot_profile(A,B);p.pop('value');phases.append(p)
        result['list_phases']=phases
    return result


def metadata(results):
    from wolfsymb import _core
    paths=['bindings/matrices.hpp','bindings/packed_matrix.hpp','bindings/residue_product.hpp','bindings/polynomial_matrix.hpp','bindings/algebra.cpp','CMakeLists.txt','python/wolfsymb/matrices.py']
    return dict(schema='wolfsymb-dot-benchmark/1',python=sys.version,platform=platform.platform(),threads=4,automatic_compact_threshold=256,
                input_sha256=base.sha(INPUT),extension_sha256=base.sha(_core.__file__),runner_sha256=base.sha(__file__),base_runner_sha256=base.sha(base.__file__),
                source_sha256={p:base.sha(base.ROOT/p) for p in paths},results=results)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('action',choices=['generate','run','worker','compare']);p.add_argument('--case',type=int);args=p.parse_args()
    if args.action=='generate':generate();return
    cases=json.loads(INPUT.read_text())['cases']
    if args.action=='worker':print(json.dumps(worker(cases[args.case])));return
    if args.action=='run':
        results=[]
        for i,c in enumerate(cases):
            run=subprocess.run([sys.executable,__file__,'worker','--case',str(i)],text=True,capture_output=True,timeout=300)
            if run.returncode:raise RuntimeError(run.stderr)
            r=json.loads(run.stdout);results.append(r);OURS.write_text(json.dumps(metadata(results),indent=2)+'\n')
            print(c['id'],{k:round(1000*r[k]['median_seconds'],4) for k in ('list_api','auto_api','packed_api','packed_with_normal') if k in r},flush=True)
        return
    ours=json.loads(OURS.read_text());mma=json.loads(MMA.read_text());assert ours['input_sha256']==mma['input_sha256']
    assert len(ours['results'])==len(mma['results'])==len(cases)
    rows=[]
    for a,b in zip(ours['results'],mma['results']):
        assert a['id']==b['id'];r=dict(id=a['id'],mathematica_ms=1000*b['median_seconds'])
        for mode in ('list_api','auto_api','packed_api'):
            if mode not in a:continue
            x=a[mode];valid=x['valid'] and b['valid'] and x['signature_sha256']==b['signature_sha256'] and x['signature_count']==b['signature_count']
            r[mode]=dict(valid=bool(valid),ms=1000*x['median_seconds'],speedup=b['median_seconds']/x['median_seconds'])
        rows.append(r);print(r)
    (HERE/'physics_stage3_dot_comparison.json').write_text(json.dumps(rows,indent=2)+'\n')
    assert all(r[k]['valid'] for r in rows for k in ('list_api','auto_api','packed_api') if k in r)

if __name__=='__main__':main()
