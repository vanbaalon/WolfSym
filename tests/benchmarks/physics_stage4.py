"""Stage 4 frozen Mathematica accuracy and complete public-evaluation timing gate.
Run: uv run --no-sync python tests/benchmarks/physics_stage4.py
Refresh Mathematica with physics_stage4.wl through Wolfbook, never a new kernel.
"""
import json
import re
import statistics
import time
from pathlib import Path
import mpmath as mp
import wolfsymb as w

HERE=Path(__file__).resolve().parent
r=w.rational
CASES=[
 ('harmonic-real','w.harmonic_number(r(1,3))','HarmonicNumber[1/3]'),
 ('harmonic-complex','w.harmonic_number(r(1,3)+w.I/7)','HarmonicNumber[1/3+I/7]'),
 ('harmonic-order-near-one','w.harmonic_number(r(2,3),1+r(1,10**40))','HarmonicNumber[2/3,1+10^-40]'),
 ('harmonic-general','w.harmonic_number(r(2,3)+w.I/5,r(3,2)+w.I/7)','HarmonicNumber[2/3+I/5,3/2+I/7]'),
 ('hurwitz-real','w.hurwitz_zeta(r(3,2),r(2,3))','HurwitzZeta[3/2,2/3]'),
 ('hurwitz-complex','w.hurwitz_zeta(r(3,2)+w.I/9,r(2,3)+w.I/5)','HurwitzZeta[3/2+I/9,2/3+I/5]'),
 ('hurwitz-near-pole','w.hurwitz_zeta(1+r(1,10**20),r(2,3))','HurwitzZeta[1+10^-20,2/3]'),
 ('stieltjes-real','w.stieltjes_gamma(1,3)','StieltjesGamma[1,3]'),
 ('stieltjes-complex','w.stieltjes_gamma(2,r(2,3)+w.I/5)','StieltjesGamma[2,2/3+I/5]'),
 ('barnes-real','w.barnes_g(r(2,3))','BarnesG[2/3]'),
 ('barnes-complex','w.barnes_g(r(-2,3)+w.I/5)','BarnesG[-2/3+I/5]'),
 ('barnes-near-zero','w.barnes_g(-2+r(1,10**20))','BarnesG[-2+10^-20]'),
 ('barnes-principal-log','w.log(w.barnes_g(r(-2,3)+w.I/5))','Log[BarnesG[-2/3+I/5]]'),
 ('whittaker','w.whittaker_w(r(1,3),r(2,5),r(3,2)+w.I/4)','WhittakerW[1/3,2/5,3/2+I/4]'),
 ('tail-log-coefficient','120*(w.harmonic_number(5)-w.EulerGamma-w.log(2))/64','120 (HarmonicNumber[5]-EulerGamma-Log[2])/64'),
 ('tail-log-squared','120*((w.EulerGamma-w.harmonic_number(5)+w.log(2))**2+w.polygamma(1,6))/64','120 ((EulerGamma-HarmonicNumber[5]+Log[2])^2+PolyGamma[1,6])/64'),
 ('weak-coupling-n4','-48*(2*w.zeta(3)-w.hurwitz_zeta(3,1-w.I/3)-w.hurwitz_zeta(3,1+w.I/3)-w.I/3*(w.hurwitz_zeta(4,1-w.I/3)-w.hurwitz_zeta(4,1+w.I/3)))','-48 (2 Zeta[3]-HurwitzZeta[3,1-I/3]-HurwitzZeta[3,1+I/3]-I/3 (HurwitzZeta[4,1-I/3]-HurwitzZeta[4,1+I/3]))'),
 ('liouville-upsilon','w.barnes_g(r(2,3)+w.I/5)*w.barnes_g(r(4,3)-w.I/5)','BarnesG[2/3+I/5] BarnesG[4/3-I/5]'),
]
for j in range(1,5):
 for label,py,wl in [('real','r(1,5)','1/5'),('negative','-r(1,5)','-1/5'),('near-unit','r(999,1000)','999/1000'),('cut-above','-r(1,5)+w.I/10**12','-1/5+I/10^12'),('cut-below','-r(1,5)-w.I/10**12','-1/5-I/10^12')]:
  CASES.append((f'theta{j}-{label}',f'w.elliptic_theta({j},r(1,3),{py})',f'EllipticTheta[{j},1/3,{wl}]'))

def inputs():
 return [dict(name=n,python=p,mathematica=m) for n,p,m in CASES]

def decimal(s):
 return re.sub(r'`[0-9.]*','',s).replace('*^','e')

def run(verify_only=False):
 reference=json.loads((HERE/'physics_stage4_mathematica.json').read_text())
 lookup={(v['name'],v['digits']):v for v in reference['rows']}
 rows=[]
 for name,source,_ in CASES:
  expr=eval(source,{'w':w,'r':r})
  for digits in (50,80):
   b=w.evaluate(expr,backend='arb',digits=digits)
   ref=lookup[name,digits]
   with mp.workdps(digits+40):
    expected=mp.mpc(decimal(ref['real']),decimal(ref['imag']))
    actual=mp.mpc(b.real,b.imag);error=abs(actual-expected)/max(1,abs(expected))
    direct=mp.mpc(decimal(ref['direct_real']),decimal(ref['direct_imag']))
    direct_error=abs(direct-expected)/max(1,abs(expected))
    direct_ok=direct_error<mp.mpf(10)**(-digits+2)
    ok=b.certified and error<mp.mpf(10)**(-digits+2)
    error=str(error)
   if verify_only:
    rows.append(dict(name=name,digits=digits,ok=ok));continue
   timings=[]
   for _ in range(7):
    start=time.perf_counter()
    for _ in range(10):w.evaluate(expr,backend='arb',digits=digits)
    timings.append((time.perf_counter()-start)/10)
   seconds=statistics.median(timings)
   rows.append(dict(name=name,digits=digits,ok=ok,scaled_error=error,real=b.real,imag=b.imag,mathematica_direct_ok=bool(direct_ok),reference_method=ref['reference_method'],mathematica_cached_seconds=ref['cached_seconds'],
                    wolfsymb_seconds=seconds,mathematica_seconds=ref['seconds'],speedup=ref['seconds']/seconds))
 if verify_only:
  assert all(row['ok'] for row in rows),[r['name'] for r in rows if not r['ok']]
  print(f'{len(rows)} frozen-reference accuracy checks passed');return
 report=dict(method='WolfSymb: 7 batches of 10 calls; bounded thread-local ordinary Stieltjes constants are reused, no expression-result cache. Mathematica: 7 individual N calls with ClearSystemCache outside timing; cached N separately recorded. Inputs constructed outside timing; public evaluate includes certified ball construction. Display and serialization excluded. Direct N rows failing accuracy cannot count as timing wins.',reference_version=reference['version'],rows=rows)
 (HERE/'physics_stage4_results.json').write_text(json.dumps(report,indent=2)+'\n')
 valid=[row for row in rows if row['mathematica_direct_ok']]
 print(f'{sum(r["ok"] for r in rows)}/{len(rows)} numeric checks; {sum(r["speedup"]>1 for r in valid)}/{len(valid)} accuracy-qualified fresh evaluations faster; median speedup {statistics.median(r["speedup"] for r in valid):.2f}x')
 assert all(row['ok'] for row in rows),[r['name'] for r in rows if not r['ok']]

if __name__=='__main__':
 import sys
 if '--inputs' in sys.argv:(HERE/'physics_stage4_inputs.json').write_text(json.dumps(inputs(),indent=2)+'\n')
 else:run('--verify' in sys.argv)
