"""Stage 5 matched-tolerance roots and interpolation, with frozen Mathematica references.
Run with Python; refresh the .wl driver only through Wolfbook on the existing kernel.
Prepared functions/interpolants are outside timings; cold root preparation is recorded separately.
"""
import json, re, statistics, time, sys
from pathlib import Path
from fractions import Fraction
import mpmath as mp
import wolfsymb as w
HERE=Path(__file__).resolve().parent
x,y=w.symbols('physics5x physics5y');r=w.rational
horizon=w.gamma(r(2,3))/w.sqrt(w.pi)*3**r(1,3)*w.hypergeometric1F1(r(-1,6),r(1,2),-x*x)-2
PROBLEMS={
 'cos-newton':(w.cos(x)-x,[x],dict(initial=1)),
 'cos-bracket':(w.cos(x)-x,[x],dict(bracket=(0,1))),
 'complex-root':(x*x+1,[x],dict(initial=1+1j)),
 'coupled-system':([x*x+y*y-1,x-y],[x,y],dict(initial=[1,1])),
 'horizon':(horizon,[x],dict(initial=3)),
 'stiff-step':([101*x-1-y*y/10,11*y/10-1],[x,y],dict(initial=[1,1])),
}

def decimal(s):return re.sub(r'`[0-9.]*','',s).replace('*^','e')
def timed(f):
 f();samples=[]
 for _ in range(7):
  start=time.perf_counter()
  for _ in range(10):f()
  samples.append((time.perf_counter()-start)/10)
 return statistics.median(samples)

def residual(name,values,ctx):
 a=values[0]
 if name.startswith('cos'):return abs(ctx.cos(a)-a)
 if name=='complex-root':return abs(a*a+1)
 if name=='coupled-system':return max(abs(a*a+values[1]**2-1),abs(a-values[1]))
 if name=='horizon':return abs(ctx.gamma(ctx.mpf(2)/3)/ctx.sqrt(ctx.pi)*ctx.root(3,3)*ctx.hyp1f1(-ctx.mpf(1)/6,ctx.mpf(1)/2,-a*a)-2)
 if name=='stiff-step':return max(abs(101*a-1-values[1]**2/10),abs(11*values[1]/10-1))
 raise ValueError(name)

def run(verify_only=False):
 reference=json.loads((HERE/'physics_stage5_mathematica.json').read_text())
 lookup={(v['name'],v['digits']):v for v in reference['rows']};rows=[]
 for name,(expr,variables,guess) in PROBLEMS.items():
  fn=w.numeric_function(expr,variables)
  for digits in (15,50,80):
   call=lambda:w.find_root(fn,digits=digits,**guess)
   out=call();assert out.converged,(name,digits,out)
   ctx=mp.mp.clone();ctx.dps=digits+40
   vals=out.root.values if isinstance(out.root,w.NumericArray) else [out.root]
   actual=[v.to_mpmath(ctx) for v in vals];ref=lookup[name,digits]
   expected=[ctx.mpc(decimal(a),decimal(b)) for a,b in zip(ref['real'],ref['imag'])]
   err=max(abs(a-b) for a,b in zip(actual,expected));res=residual(name,actual,ctx)
   tolerance=ctx.mpf(10)**(-digits+3)
   ok=err<10*tolerance and res<10*tolerance
   row=dict(name=name,digits=digits,ok=bool(ok),independent_residual=str(res),reference_error=str(err),iterations=out.iterations,evaluations=out.evaluations)
   if not verify_only:
    seconds=timed(call);cold=timed(lambda:w.find_root(expr,variables,digits=digits,**guess))
    row.update(seconds=seconds,construction_inclusive_seconds=cold,mathematica_seconds=ref['seconds'],speedup=ref['seconds']/seconds)
   rows.append(row)
 for kind in ('linear','hermite','hermite-derivative'):
  knots=[Fraction(i,16) for i in range(129)];values=[q**3-2*q+1 for q in knots]
  f=w.interpolation(knots,values,derivatives=None if kind=='linear' else [3*q*q-2 for q in knots])
  q=Fraction(37,32)
  for digits in (15,50,80):
   call=lambda:f.derivative(q,digits=digits) if kind=='hermite-derivative' else f(q,digits=digits)
   out=call();ref=lookup[kind,digits];ctx=mp.mp.clone();ctx.dps=digits+30
   err=abs(out.to_mpmath(ctx)-ctx.mpf(decimal(ref['real'][0])))
   row=dict(name=kind,digits=digits,ok=bool(err<ctx.mpf(10)**(-digits+3)),reference_error=str(err))
   if not verify_only:
    points=[q+Fraction(k,10000) for k in range(100)]
    batch=lambda:[f.derivative(p,digits=digits) if kind=='hermite-derivative' else f(p,digits=digits) for p in points]
    seconds=timed(batch)/100;row.update(seconds=seconds,mathematica_seconds=ref['seconds'],speedup=ref['seconds']/seconds)
   rows.append(row)
 assert all(row['ok'] for row in rows),[row for row in rows if not row['ok']]
 if verify_only:print(len(rows),'frozen-reference and independent residual checks passed');return
 import numpy,scipy,platform
 report=dict(method='7 batches of 10 public calls, median per call, warmed imports. Prepared expression DAGs and interpolants outside timing; root construction-inclusive cost also recorded. Mathematica uses FindRoot at equal working digits and goals digits-3, warm kernel. Interpolation loops over 100 varying points per batch to prevent constant-call folding. No answer cache or display serialization timed. NumericValue construction is included. Root estimates are uncertified. Concurrent shared-host load can affect ratios.',versions=dict(python=platform.python_version(),numpy=numpy.__version__,scipy=scipy.__version__,mpmath=mp.__version__,mathematica=reference['version']),rows=rows)
 (HERE/'physics_stage5_results.json').write_text(json.dumps(report,indent=2)+'\n')
 for row in rows:print(row['name'],row['digits'],f"{row['seconds']*1e6:.1f} us",f"{row['speedup']:.2f}x")
if __name__=='__main__':run('--verify-only' in sys.argv)
