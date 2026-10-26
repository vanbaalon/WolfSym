"""Stage 3 follow-up: frozen large exact matrices and the original 13 cases.

Generate once; evaluate the generated WL through Wolfbook. Public call timing
uses the original protocol. Large signatures hash every scalar, outside timing.
"""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import random
import subprocess
import sys

import physics_stage3 as small

HERE = Path(__file__).resolve().parent
INPUT = HERE / 'physics_stage3_scale_inputs.json'


def generate():
    rng = random.Random(20261027)
    def dense(n, m=None):
        return [[20*n if i == j else rng.randrange(-9,10) for j in range(m or n)] for i in range(n)]
    cases=[]
    for n in [128,256,512]:
        cases.append(dict(id=f'dot-{n}',op='dot',A=dense(n),B=dense(n)))
    for n,k in [(128,1),(256,4)]:
        B=[[rng.randrange(-9,10) for _ in range(k)] for _ in range(n)]
        cases.append(dict(id=f'solve-{n}x{k}',op='solve',A=dense(n),B=[r[0] for r in B] if k==1 else B))
    cases.append(dict(id='rank-512x640',op='rank',A=dense(512,640),B=None))
    A=dense(128,160)
    for op in ['null','rref']:
        cases.append(dict(id=f'{op}-128x160',op=op,A=A,B=None))
    cases.append(dict(id='det-256',op='det',A=dense(256),B=None))
    for n in [1024,4096]:
        entries=[[i,j,5 if i==j else -1] for i in range(n) for j in range(max(0,i-1),min(n,i+2))]
        if n==1024:
            B=[rng.randrange(-3,4) for _ in range(n)]
        else:
            exact=[i%11-5 for i in range(n)]
            B=[5*exact[i]-(exact[i-1] if i else 0)-(exact[i+1] if i+1<n else 0) for i in range(n)]
        cases.append(dict(id=f'sparse-tridiagonal-{n}',op='solve',A=entries,B=B,sparse_shape=[n,n],
                          rhs_design='random' if n==1024 else 'manufactured bounded integer solution'))
    INPUT.write_text(json.dumps(dict(seed=20261027,cases=cases),separators=(',',':'))+'\n')
    # Preserve the old input/results and reuse its mathematical expressions.
    src=(HERE/'physics_stage3.wl').read_text()
    src=src.replace('physics_stage3_inputs.json','physics_stage3_scale_inputs.json').replace('physics_stage3_mathematica.json','physics_stage3_scale_mathematica.json')
    src=src.replace('reps=1,valid,signature,rank,n,','reps=1,valid,signature,signatureFile,signatureHash,rank,n,')
    src=src.replace('Length[v]==Last[Dimensions[a]]-Length[a]&&','Length[v]==Last[Dimensions[a]]-Length[a]&&MatrixRank[v]==Length[v]&&')
    needle='   <|"id"->c["id"]'
    pos=src.index(needle)
    src=src[:pos]+'''   signatureFile=FileNameJoin[{path,"physics_stage3_scale_signature.tmp"}];
   Export[signatureFile,StringRiffle[signature,"\\n"]<>"\\n","Text",CharacterEncoding->"UTF8"];
   signatureHash=FileHash[signatureFile,"SHA256","HexString"];DeleteFile[signatureFile];
'''+src[pos:]
    src=src.replace('"signature"->signature','"signature_sha256"->signatureHash,"signature_count"->Length[signature]')
    src=src.replace('TimeConstrained[run[c],120','TimeConstrained[run[c],180')
    (HERE/'physics_stage3_scale.wl').write_text(src)


def worker(case):
    # Keep full exact signatures only long enough to hash them; timings exclude this.
    result=small.worker(case)
    if case['op']=='null':
        import wolfsymb as w
        fn,_,_=small.load_case(case)
        value=fn()
        result['valid'] = result['valid'] and w.matrix_rank(value)==len(value)
    signature=result.pop('signature')
    result['signature_count']=len(signature)
    result['signature_sha256']=hashlib.sha256(('\n'.join(signature)+'\n').encode()).hexdigest()
    return result


def metadata(results, input_path):
    from wolfsymb import _core
    paths=['python/wolfsymb/matrices.py','python/wolfsymb/assumptions.py','python/wolfsymb/algebra.py',
           'bindings/matrices.hpp','bindings/coefficient_tensors.hpp','bindings/algebra.cpp','cpp/linear/solve.cpp']
    return dict(schema='wolfsymb-physics-matrix-benchmark/2',system='WolfSymb',python=sys.version,
                platform=platform.platform(),threads=4,input_sha256=small.sha(input_path),
                extension_sha256=small.sha(_core.__file__),runner_sha256=small.sha(__file__),
                source_sha256={p:small.sha(small.ROOT/p) for p in paths},results=results)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['generate','run','worker','compare'])
    p.add_argument('--suite',choices=['large','small'],default='large')
    p.add_argument('--case',type=int)
    args=p.parse_args()
    if args.action=='generate':generate();return
    input_path=INPUT if args.suite=='large' else small.INPUT
    output=HERE/('physics_stage3_scale_after.json' if args.suite=='large' else 'physics_stage3_followup_after.json')
    cases=json.loads(input_path.read_text())['cases']
    if args.action=='worker':
        print(json.dumps(worker(cases[args.case]) if args.suite=='large' else small.worker(cases[args.case])));return
    if args.action=='run':
        results=[]
        for i,c in enumerate(cases):
            try:
                run=subprocess.run([sys.executable,__file__,'worker','--suite',args.suite,'--case',str(i)],capture_output=True,text=True,timeout=300)
                r=json.loads(run.stdout) if run.returncode==0 else dict(id=c['id'],error=run.stderr[-2000:])
            except subprocess.TimeoutExpired:
                r=dict(id=c['id'],timeout=True)
            results.append(r)
            print(c['id'],round(1000*r['median_seconds'],3) if 'median_seconds' in r else r,'ms',r.get('valid',False),flush=True)
            # Checkpoint completed cases so a slow later case cannot hide earlier results.
            output.write_text(json.dumps(metadata(results,input_path),indent=2)+'\n')
        return
    ours=json.loads(output.read_text())
    theirs=json.loads((HERE/('physics_stage3_scale_mathematica.json' if args.suite=='large' else 'physics_stage3_followup_mathematica.json')).read_text())
    assert ours['input_sha256']==theirs['input_sha256']
    assert len(ours['results'])==len(theirs['results'])==len(cases)
    rows=[]
    for a,b in zip(ours['results'],theirs['results']):
        assert a['id']==b['id']
        valid=a.get('valid',False) and b.get('valid',False)
        if valid:
            valid= a['signature_sha256']==b['signature_sha256'] and a['signature_count']==b['signature_count'] if args.suite=='large' else a['signature']==b['signature']
        row=dict(id=a['id'],valid=bool(valid))
        if 'median_seconds' in a and 'median_seconds' in b:
            row.update(wolfsymb_ms=1000*a['median_seconds'],mathematica_ms=1000*b['median_seconds'],speedup=b['median_seconds']/a['median_seconds'])
        else:row.update(wolfsymb=a,mathematica=b)
        rows.append(row);print(row['id'],'PASS' if valid else 'FAIL',f"{row['speedup']:.3f}x" if 'speedup' in row else 'no timing')
    (HERE/('physics_stage3_scale_comparison.json' if args.suite=='large' else 'physics_stage3_followup_comparison.json')).write_text(json.dumps(rows,indent=2)+'\n')
    if not all(r['valid'] for r in rows):raise SystemExit(1)


if __name__=='__main__':main()
