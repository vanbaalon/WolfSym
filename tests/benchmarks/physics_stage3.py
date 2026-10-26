"""Exact Stage 3 comparison. Generate WL, run it through Wolfbook, then compare.

Inputs/setup and correctness checks are outside timings. Each side records its
first call and five warmed batches, calibrated to >=50ms (max 100 calls/batch).
Public API dispatch, computation and result construction are inside timings.
No GPU or floating point answer may replace an exact result.
"""
from __future__ import annotations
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

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
INPUT = HERE / "physics_stage3_inputs.json"
WL = HERE / "physics_stage3.wl"


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def generate():
    rng = random.Random(20261026)
    def dense(n, m=None):
        m = m or n
        return [[(20*n if i == j else rng.randrange(-9,10)) for j in range(m)] for i in range(n)]
    cases = []
    def case(name, op, A, B=None, **extra):
        cases.append(dict(id=name, op=op, A=A, B=B, **extra))
    case("dense-solve-64", "solve", dense(64), [rng.randrange(-9,10) for _ in range(64)])
    case("multiple-rhs-48x8", "solve", dense(48), [[rng.randrange(-9,10) for _ in range(8)] for _ in range(48)])
    sparse = [[i,j,5 if i == j else -1] for i in range(256) for j in range(max(0,i-1),min(256,i+2))]
    case("sparse-tridiagonal-256", "solve", sparse, [int(i%7)-3 for i in range(256)], sparse_shape=[256,256])
    rectangular = dense(48,64)
    for name,op in [("rank-48x64","rank"),("nullspace-48x64","null"),("rref-48x64","rref")]:
        case(name,op,rectangular)
    case("determinant-48", "det", dense(48))
    case("dot-48", "dot", dense(48), dense(48))
    case("power-12", "power", dense(12), exponent=8)
    case("parameter-solve-4", "solve", [["g+5",1,0,0],[1,"g+6",1,0],[0,1,"g+7",1],[0,0,1,"g+8"]], [1,2,3,4])
    case("coefficient-tensors", "coeff", [f"(x1+{i+1}*x2+x3)^3+x4*x5+{i}*x6+g" for i in range(24)])
    case("lattice-16x20", "lll", [[rng.randrange(-1000,1001) for _ in range(20)] for _ in range(16)])
    case("reusable-apply-32x4", "reuse", dense(32), [[rng.randrange(-9,10) for _ in range(4)] for _ in range(32)])
    INPUT.write_text(json.dumps({"seed":20261026,"cases":cases},indent=2)+"\n")
    program = r'''(* Generated exact benchmark; evaluate via Wolfbook, not a headless kernel. *)
Module[{data, rows, run, path, result},
 path = DirectoryName[$InputFileName];
 data = Import[FileNameJoin[{path,"physics_stage3_inputs.json"}],"RawJSON"];
 run[c_] := Module[{a,b,fn,v,first,times,batch,dt,reps=1,valid,signature,rank,n,setup=0,op=c["op"],g,x1,x2,x3,x4,x5,x6,convert},
   convert[z_String] := ToExpression[z,InputForm]; convert[z_List] := convert /@ z; convert[z_] := z;
   a=convert[c["A"]]; b=convert[c["B"]];
   If[KeyExistsQ[c,"sparse_shape"],a=SparseArray[(#[[1;;2]]+1 -> #[[3]])& /@ a,c["sparse_shape"]]];
   Switch[op,
     "solve", fn=Function[Null,LinearSolve[a,b]],
     "rank", fn=Function[Null,MatrixRank[a]],
     "null", fn=Function[Null,NullSpace[a]],
     "rref", fn=Function[Null,RowReduce[a]],
     "det", fn=Function[Null,Det[a]],
     "dot", fn=Function[Null,a.b],
     "power", fn=Function[Null,MatrixPower[a,c["exponent"]]],
     "coeff", fn=Function[Null,CoefficientArrays[a,{x1,x2,x3,x4,x5,x6}]],
     "lll", fn=Function[Null,LatticeReduce[a]],
     "reuse", setup=First[AbsoluteTiming[With[{f=LinearSolve[a]},fn=Function[Null,f[b]]]]]
   ];
   {first,v}=AbsoluteTiming[fn[]];
   While[True,dt=First[AbsoluteTiming[Do[fn[],{reps}]]];If[dt>=0.05||reps>=100,Break[]];reps=Min[100,2*reps]];
   times=Table[First[AbsoluteTiming[Do[fn[],{reps}]]]/reps,{5}];
   valid=Switch[op,
     "solve"|"reuse",And@@(TrueQ[Together[#]==0]& /@ Flatten[Normal[a.v-b]]),
     "rank",v==Length[a],
     "null",Length[v]==Last[Dimensions[a]]-Length[a]&&And@@(TrueQ[#==0]& /@ Flatten[a.Transpose[v]]),
     "rref",n=Length[a];v[[All,1;;n]]==IdentityMatrix[n]&&And@@(TrueQ[#==0]& /@ Flatten[a.Join[-v[[All,n+1;;]],IdentityMatrix[Last[Dimensions[a]]-n]]]),
     "coeff",And@@(TrueQ[Expand[#]==0]& /@ (Normal[v[[1]]]+v[[2]].{x1,x2,x3,x4,x5,x6}+v[[3]].{x1,x2,x3,x4,x5,x6}.{x1,x2,x3,x4,x5,x6}+v[[4]].{x1,x2,x3,x4,x5,x6}.{x1,x2,x3,x4,x5,x6}.{x1,x2,x3,x4,x5,x6}-a)),
     "lll",Det[v.Transpose[v]]==Det[a.Transpose[a]],
     _,True];
   signature=Switch[op,"null",{Length[v]},"coeff",{Length[v]},"lll",{Det[v.Transpose[v]]},_,Flatten[{Normal[v]}]];
   signature=ToString[#,InputForm]& /@ (Together[signature/.{g->3,x1->2,x2->3,x3->5,x4->7,x5->11,x6->13}]);
   <|"id"->c["id"],"first_seconds"->first,"operator_setup_seconds"->setup,"samples_seconds"->times,"median_seconds"->Median[times],"batch_repetitions"->reps,"valid"->valid,"signature"->signature|>
 ];
 rows=Table[TimeConstrained[run[c],120,<|"id"->c["id"],"timeout"->True|>],{c,data["cases"]}];
 result=<|"schema"->"wolfsymb-physics-matrix-benchmark/1","system"->"Mathematica","version"->$Version,"system_id"->$SystemID,"processor_count"->$ProcessorCount,"input_sha256"->FileHash[FileNameJoin[{path,"physics_stage3_inputs.json"}],"SHA256","HexString"],"results"->rows|>;
 Export[FileNameJoin[{path,"physics_stage3_mathematica.json"}],result,"RawJSON"];
 Grid[Prepend[({#["id"],#["median_seconds"],#["valid"]}& /@ rows),{"Task","Seconds (median)","Checked"}],Frame->All]
]
'''
    # Symbols parsed by ToExpression must resolve to the same localized variables.
    program=program.replace(',g,x1,x2,x3,x4,x5,x6,convert}',',convert}')
    WL.write_text(program)


def load_case(c):
    import wolfsymb as w
    def convert(x):
        return [convert(v) for v in x] if isinstance(x,list) else w.parse(x) if isinstance(x,str) else w.number(x) if isinstance(x,int) else x
    A,B=convert(c['A']),convert(c['B'])
    if 'sparse_shape' in c:
        A=w.SparseArray({(i,j):v for i,j,v in c['A']},c['sparse_shape'])
    functions={'solve':lambda:w.linear_solve(A,B,report=True)['value'], 'rank':lambda:w.matrix_rank(A,report=True)['value'],
               'null':lambda:w.null_space(A,report=True)['value'], 'rref':lambda:w.row_reduce(A,report=True)['value'],
               'det':lambda:w.matrix_det(A), 'dot':lambda:w.matrix_dot(A,B),
               'power':lambda:w.matrix_power(A,c.get('exponent',1)), 'lll':lambda:w.lattice_reduce(A),
               'coeff':lambda:w.coefficient_arrays(A,list(w.symbols('x1 x2 x3 x4 x5 x6')))}
    if c['op']=='reuse':
        start=time.perf_counter();f=w.linear_solve(A);setup=time.perf_counter()-start
        functions['reuse']=lambda:f(B)
        functions['reuse'].operator_setup_seconds=setup
    return functions[c['op']],A,B


def flatten(x):
    import wolfsymb as w
    if isinstance(x,(w.SparseArray,w.PackedMatrix)): x=x.normal()
    return [z for v in x for z in flatten(v)] if isinstance(x,(list,tuple)) else [x]


def validate(c,v,A,B):
    import wolfsymb as w
    def normal(x):return x.normal() if isinstance(x,(w.SparseArray,w.PackedMatrix)) else x
    def zero(x):return all(w.together(z)==0 for z in flatten(x))
    op=c['op'];valid=True
    if op in ('solve','reuse'):
        got=normal(w.matrix_dot(A,v));bb=normal(B)
        valid=all(w.together(i-j)==0 for i,j in zip(flatten(got),flatten(bb)))
    if op=='rank': valid=v==len(A)
    if op=='null': valid=len(v)==len(A[0])-len(A) and zero(w.matrix_dot(A,w.matrix_transpose(v)))
    if op=='rref':
        n=len(A); m=len(A[0])-n
        valid=v[:n] and all(v[i][j]==int(i==j) for i in range(n) for j in range(n))
        valid=valid and zero(w.matrix_dot(A,[[-q for q in row[n:]] for row in v]+[[int(i==j) for j in range(m)] for i in range(m)]))
    if op=='coeff':
        out=v[0];xs=list(w.symbols('x1 x2 x3 x4 x5 x6'))
        for degree,t in enumerate(v[1:],1):
            for _ in range(degree):t=w.matrix_dot(t,xs)
            out=out+t
        valid=all(w.expand(p-q)==0 for p,q in zip(normal(out),A))
    if op=='lll':
        gram=w.matrix_det(w.matrix_dot(A,w.matrix_transpose(A)))
        gram_out=w.matrix_det(w.matrix_dot(v,w.matrix_transpose(v)))
        valid=gram==gram_out;signature=[gram_out]
    elif op in ('null','coeff'):signature=[len(v)]
    else:signature=flatten(v)
    subs=dict(zip(w.symbols('g x1 x2 x3 x4 x5 x6'),[3,2,3,5,7,11,13]))
    signature=[str(w.together(w.substitute(w.number(z) if isinstance(z,int) else z,subs))) for z in signature]
    return bool(valid),signature


def worker(c):
    import wolfsymb as w
    w.set_threads(4)
    fn,A,B=load_case(c)
    start=time.perf_counter();v=fn();first=time.perf_counter()-start
    reps=1
    while True:
        start=time.perf_counter()
        for _ in range(reps):fn()
        elapsed=time.perf_counter()-start
        if elapsed>=.05 or reps>=100:break
        reps=min(100,2*reps)
    samples=[]
    for _ in range(5):
        start=time.perf_counter()
        for _ in range(reps):fn()
        samples.append((time.perf_counter()-start)/reps)
    valid,signature=validate(c,v,A,B)
    return dict(id=c['id'],first_seconds=first,operator_setup_seconds=getattr(fn,"operator_setup_seconds",0),samples_seconds=samples,median_seconds=statistics.median(samples),
                batch_repetitions=reps,valid=valid,signature=signature)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=['generate','run','compare','worker'])
    parser.add_argument('--output',type=Path)
    parser.add_argument('--case',type=int)
    args=parser.parse_args()
    if args.action=='generate':generate();return
    cases=json.loads(INPUT.read_text())['cases']
    if args.action=='worker':print(json.dumps(worker(cases[args.case])));return
    if args.action=='run':
        import wolfsymb as w
        from wolfsymb import _core
        results=[]
        for i,c in enumerate(cases):
            p=subprocess.run([sys.executable,__file__,'worker','--case',str(i)],capture_output=True,text=True,timeout=180)
            if p.returncode:raise RuntimeError(p.stderr)
            r=json.loads(p.stdout); results.append(r)
            print(c['id'],round(r['median_seconds']*1000,3),'ms',r['valid'],flush=True)
        data=dict(schema='wolfsymb-physics-matrix-benchmark/1',system='WolfSymb',python=sys.version,platform=platform.platform(),
                  threads=4,input_sha256=sha(INPUT),runner_sha256=sha(__file__),extension_sha256=sha(_core.__file__),
                  source_sha256={p:sha(ROOT/p) for p in ['python/wolfsymb/matrices.py','cpp/linear/solve.cpp','bindings/algebra.cpp','bindings/matrices.hpp']},results=results)
        args.output.write_text(json.dumps(data,indent=2)+'\n');return
    ours=json.loads(args.output.read_text());theirs=json.loads((HERE/'physics_stage3_mathematica.json').read_text())
    assert ours['input_sha256']==theirs['input_sha256']
    rows=[]
    for a,b in zip(ours['results'],theirs['results']):
        assert a['id']==b['id']
        passed=a['valid'] and b['valid'] and a['signature']==b['signature']
        ratio=b['median_seconds']/a['median_seconds']
        rows.append(dict(id=a['id'],valid=passed,wolfsymb_ms=a['median_seconds']*1000,mathematica_ms=b['median_seconds']*1000,speedup=ratio))
        print(a['id'], 'PASS' if passed else 'FAIL',f'{ratio:.3f}x')
    (HERE/'physics_stage3_comparison.json').write_text(json.dumps(rows,indent=2)+'\n')
    if not all(r['valid'] for r in rows):raise SystemExit(1)


if __name__=='__main__':main()
