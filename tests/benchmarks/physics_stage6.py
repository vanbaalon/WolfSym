"""Matched public calls; independently validate returned spectra and exponentials.
Refresh WL references only through Wolfbook on an existing kernel. Authored analogues.
"""
from pathlib import Path
from fractions import Fraction as F
import json,re,time,statistics,platform,sys
import numpy as np
import scipy,scipy.sparse as sp
import mpmath as mp
import wolfsymb as w
HERE=Path(__file__).resolve().parent

def decimal(s):return re.sub(r'`[0-9.]*','',s).replace('*^','e')
def timed(fn,n):
 fn();reps=1 if n>128 else 5;samples=[]
 for _ in range(5):
  t=time.perf_counter()
  for _ in range(reps):fn()
  samples.append((time.perf_counter()-t)/reps)
 return statistics.median(samples)

def cases():
 q=np.eye(6,dtype=int)-np.roll(np.eye(6,dtype=int),-1,axis=0)
 mag=[[F(5*int(x),4) for x in row] for row in q.T@q]
 small=[('companion',[[0,0,2],[1,0,0],[0,1,0]],'spectrum'),
        ('degenerate',[[2,1,1],[1,2,1],[1,1,2]],'spectrum'),
        ('complex-hermitian',[[2,w.I],[-w.I,2]],'spectrum'),
        ('magnon-analogue',mag,'spectrum'),
        ('mass-stability',[[2,F(3,2),0,0],[F(3,2),1,0,0],[0,0,3,0],[0,0,0,4]],'spectrum'),
        ('jordan-exp',[[int(i==j or j==i+1) for j in range(6)] for i in range(6)],'exp')]
 for name,a,op in small:
  for d in (15,50,80):yield name,a,d,op
 for n in (64,256,512):
  ids=np.arange(n);a=1/(1+abs(ids[:,None]-ids[None,:]));np.fill_diagonal(a,2)
  yield f'dense-{n}',a,15,'spectrum'
 for n in (8,16):
  a=[[F(2) if i==j else F(1,1+abs(i-j)) for j in range(n)] for i in range(n)]
  yield f'dense-mp-{n}',a,80,'spectrum'
 for n in (512,4096,8192):
  yield f'sparse-{n}',sp.diags([-np.ones(n-1),2*np.ones(n),-np.ones(n-1)],[-1,0,1],format='csc'),15,'partial'

def run(verify_only=False):
 refs={}
 for group in ('small','dense','sparse'):
  for row in json.loads((HERE/f'physics_stage6_{group}_mathematica.json').read_text())['rows']:refs[row['name'],row['digits']]=row
 rows=[]
 for name,a,d,op in cases():
  n=a.shape[0] if hasattr(a,'shape') else len(a)
  fn=(lambda:w.numerical_matrix_exp(a,digits=d)) if op=='exp' else (lambda:w.eigensystem(a,digits=d,**(dict(k=4,sigma=0,tolerance=1e-13) if op=='partial' else {})))
  out=fn();c=mp.mp.clone();c.dps=d+35
  if op=='exp':
   z=[v.to_mpmath(c) for v in out.values] if isinstance(out,w.NumericArray) else [c.mpc(complex(v)) for v in out.flat]
   expected=[c.e/c.factorial(j-i) if j>=i else 0 for i in range(n) for j in range(n)]
   independent=max(abs(x-y) for x,y in zip(z,expected));res=independent
  else:
   assert out.complete,(name,out.reason)
   z=[v.to_mpmath(c) for v in out.values];res=max(c.mpf(v) for v in out.residuals)
   if name=='companion':independent=max(abs(v**3-2) for v in z)
   elif name=='magnon-analogue':
    expected=[c.mpf(5)/4*(2-2*c.cos(2*c.pi*k/6)) for k in range(6)]
    independent=max(min(abs(v-t) for t in expected) for v in z)
   elif name=='mass-stability':
    expected=[(3-c.sqrt(10))/2,(3+c.sqrt(10))/2,3,4]
    independent=max(min(abs(v-t) for t in expected) for v in z)
    assert min(c.re(v) for v in z)<0
   elif op=='partial':
    expected=[2-2*c.cos(c.pi*j/(n+1)) for j in range(1,5)]
    independent=max(min(abs(v-t) for t in expected) for v in z)
   else:independent=res
  ref=refs[name,d];expected=[c.mpc(decimal(x),decimal(y)) for x,y in zip(ref['real'],ref['imag'])]
  # Minimum-cost matching for machine data; high precision greedy multiset matching.
  remaining=list(expected);error=c.mpf(0)
  for x in z:
   j=min(range(len(remaining)),key=lambda j:abs(x-remaining[j]));error=max(error,abs(x-remaining.pop(j)))
  bound=c.mpf(10)**(-d+4)
  reference_ok=error<bound
  assert reference_ok and independent<bound and res<bound,(name,d,error,independent,res)
  secs=None if verify_only else timed(fn,n)
  rows.append(dict(name=name,digits=d,dimension=n,operation=op,ok=True,independent_error=str(independent),residual=str(res),mathematica_error=str(error),mathematica_reference_ok=bool(reference_ok),seconds=secs,mathematica_seconds=ref['seconds'],speedup=None if secs is None or not reference_ok else ref['seconds']/secs))
  print(name,d,secs,flush=True)
 result=dict(environment=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,mpmath=mp.__version__,machine=platform.platform()),methodology='Public calls with validation/result construction included; prepared input, warm call, median of five batches; eigenvector columns, no answer cache; authored analogues. Mathematica values matched as a multiset.',rows=rows)
 if not verify_only:(HERE/'physics_stage6_results.json').write_text(json.dumps(result,indent=2)+'\n')
 return result
if __name__=='__main__':run('--verify-only' in sys.argv)
