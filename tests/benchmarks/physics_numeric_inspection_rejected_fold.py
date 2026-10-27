"""Rejected experiment: reduce(operator.add) preserves left folding but is slower.

Only synthetic input/add instructions are supported by the experimental compiler;
this is a benchmark artifact and is never used by the numerical evaluator.
"""
import time,statistics,json,operator,functools,argparse
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument("--output",type=Path,required=True);a=p.parse_args()
from wolfsymb.numerics.functions import _compile_program
from wolfsymb.numerics.values import context

def folded(program,ctx):
 lines=['def evaluate(xs):']
 for i,(kind,a) in enumerate(program):
  rhs=f'xs[{a}]' if kind=='input' else 'fold_add(('+','.join(f'v{k}' for k in a)+',))'
  lines.append(f'    v{i} = {rhs}')
 lines.append(f'    return v{len(program)-1}')
 env={'fold_add':functools.partial(functools.reduce,operator.add),'__builtins__':{}}
 exec(compile('\n'.join(lines),'<folded>','exec'),env);return env['evaluate']
rows=[]
for n in (16,64,256,1024,4096,20000):
 p=[('input',i) for i in range(n)]+[('add',list(range(n)))];xs=[1e20,1.,-1e20]+[.3]*(n-3);c=context(15)
 row={'n':n}
 results=[]
 for label,compiler in [('chain',_compile_program),('fold',folded)]:
  ts=[]
  for _ in range(5):
   t=time.perf_counter();fn=compiler(p,c);ts.append(time.perf_counter()-t)
  start=time.perf_counter()
  for _ in range(100):result=fn(xs)
  row[label]={'compile':statistics.median(ts),'evaluate':(time.perf_counter()-start)/100,'result':result,'samples':ts};results.append(result)
 assert results[0]==results[1]
 rows.append(row);print(n,[(k,round(row[k]['compile']*1e3,3),round(row[k]['evaluate']*1e6,3)) for k in ('chain','fold')],flush=True)
a.output.write_text(json.dumps(rows,indent=2)+'\n')
