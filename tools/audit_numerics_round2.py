"""Hash-verify the archived census and probe current gaps using authored inputs only.

Original notebook code is never executed. Body-review receipts are produced via
Wolfbook, not this script. Symbol presence from the old held extraction is not a
call count or a statement that a whole notebook can execute.
"""
from pathlib import Path
import argparse,hashlib,io,json,platform,subprocess,math,re
ROOT=Path(__file__).resolve().parents[1]
HEADS='NDSolve FindRoot NIntegrate Interpolation Eigensystem Eigenvalues LinearSolve FindMinimum FindMaximum NMinimize NMaximize FindFit MatrixExp WorkingPrecision AccuracyGoal PrecisionGoal'.split()

def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def audit(evidence_root=ROOT):
 import wolfsymb as w
 import numpy as np
 import scipy
 import scipy.sparse as sp
 from wolfsymb.convert import convert_text
 from wolfsymb.script import run_text
 old=json.loads((ROOT/'docs_external/development/notebook-gap-audit-2026-10-26.json').read_text())
 archive=evidence_root/'wolf_neural_module/local/arxiv-hep-th-notebooks'
 for r in old['sources']:
  assert digest(archive/r['file'])==r['notebook_sha256'],r['file']
  assert digest(evidence_root/r['extraction_file'])==r['extraction_sha256'],r['file']
 rows=[]
 def classify(name,result):
  if name=='interior_ivp_initial_point':
   ok=result.complete and all(abs(float(result(z).values[0])-math.exp(-z))<1e-8 for z in [-1,0,1])
  elif name=='coupled_highest_derivatives':
   a=1/math.sqrt(2);expected=[math.cosh(a)-a*math.sinh(a),-a*math.sinh(a)]
   ok=result.complete and all(abs(float(v)-e)<1e-8 for v,e in zip(result(1).values,expected))
  elif name in ('numeric_callback_minimum','numeric_function_minimum'):
   ok=result.converged and abs(float(result.point[0])-1)<1e-8 and abs(float(result.value))<1e-12
  elif name=='converted_find_fit':ok='{a -> 1, b -> 2}' in result['output']
  elif name=='converted_find_maximum':ok=bool(re.search(r'\{-?0, \{x -> 1\}\}',result['output']))
  elif name=='default_interpolation_midpoint':
   return 'semantically_different' if abs(float(result)-0.5)<1e-12 else 'unverified'
  else:return 'unverified'
  return 'delivered_for_authored_probe' if ok else 'unverified'
 def probe(name,call):
  try:
   result=call();rows.append(dict(name=name,status='returned',classification=classify(name,result),result=str(result)[:1000]))
  except Exception as e:rows.append(dict(name=name,status='exception',classification='still_rejected',exception=type(e).__name__,message=str(e).split('\n  in:')[0][:1000]))
 x,t,u,v=w.symbols('round2x round2t round2u round2v');f=w.function('round2f',1);g=w.function('round2g',1)
 probe('interior_ivp_initial_point',lambda:w.ndsolve([(w.diff(f(t),t),-f(t)),(f(0),1)],f(t),(t,-1,1)))
 probe('coupled_highest_derivatives',lambda:w.ndsolve([(w.diff(f(t),t)+w.diff(g(t),t),-f(t)),(w.diff(f(t),t)-w.diff(g(t),t),-g(t)),(f(0),1),(g(0),0)],[f(t),g(t)],(t,0,1)))
 probe('numeric_callback_minimum',lambda:w.find_minimum(lambda x:(x-1)**2,x,0))
 probe('numeric_function_minimum',lambda:w.find_minimum(w.NumericFunction((x-1)**2,x),x,0))
 probe('multiprecision_nonlinear_constraint',lambda:w.find_minimum(x*x,x,1,constraints=[w.le(x*x,2)],digits=50))
 probe('multiprecision_radau',lambda:w.solve_ivp(w.ODESystem([-1000*u-u*u],[u],t),(0,1),[1],digits=50,method='Radau'))
 probe('sparse_generalized_eigenproblem',lambda:w.eigensystem(sp.diags(np.arange(1,9),dtype=float),b=sp.eye(8),k=2))
 probe('four_dimensional_quadrature',lambda:w.nintegrate(1,(x,0,1),(t,0,1),(u,0,1),(v,0,1)))
 probe('multiprecision_gauss_kronrod_option',lambda:w.nintegrate(w.exp(-x*x),(x,0,1),digits=50,method='gauss-kronrod'))
 probe('default_interpolation_midpoint',lambda:w.interpolation([0,1,2],[0,1,4])(w.rational(1,2)))
 def converted(source):
  out=io.StringIO();text=convert_text(source);run_text(text,out=out,echo=True);return dict(converted=text,output=out.getvalue())
 for name,source in [('converted_find_fit','FindFit[{{0,1},{1,3},{2,5}},a+b*x,{a,b},x]'),('converted_find_maximum','FindMaximum[-(x-1)^2,{x,0}]'),('converted_linear_nminimize','NMinimize[{x,0<=x<=1},x]')]:probe(name,lambda source=source:converted(source))
 paths=sorted((ROOT/'python/wolfsymb/numerics').glob('*.py'))+[ROOT/'python/wolfsymb/convert.py',ROOT/'python/wolfsymb/script.py',Path(w._core.__file__),Path(__file__)]
 return dict(schema='wolfsymb-numerics-round2-audit/1',date='2026-10-27',head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),method=__doc__,notebooks_verified=len(old['sources']),papers=old['papers'],prior_census_totals=old['totals'],prior_symbol_evidence={h:old['symbols'].get(h,{}) for h in HEADS},python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,implementation_sha256={str(p.relative_to(ROOT)) if p.is_relative_to(ROOT) else str(p):digest(p) for p in paths},public_exports={name:hasattr(w,name) for name in ('least_squares','find_fit','find_maximum','solve_bvp','continue_root','expm_multiply')},authored_probes=rows,limitations=['Source hashes identify the inspected implementation and native binary; the evidence root is read-only and may differ from the implementation checkout.','Body evidence is targeted Wolfbook source inspection; parse recoveries and capped earlier extraction prevent a whole-corpus completeness claim.','Exceptions confirm bounded API gaps; no Mathematica timing comparison is performed in this planning audit.'])

if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--evidence-root',type=Path,default=ROOT);p.add_argument('--output',type=Path,required=True);a=p.parse_args();d=audit(a.evidence_root);a.output.write_text(json.dumps(d,indent=2)+'\n');print(json.dumps(dict(notebooks_verified=d['notebooks_verified'],probes=d['authored_probes'],exports=d['public_exports']),indent=2))
