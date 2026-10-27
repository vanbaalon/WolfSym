"""Authored Laurent-coefficient reconstruction of Curvature.nb, never notebook execution.

The rational Zhukovsky Jacobian is x^2/(g*(x^2-1)). All series cutoffs and
G-index folds follow the source manifest. Arithmetic is independently implemented.
"""
from fractions import Fraction as F
import mpmath as mp
import wolfsymb as w

class Laurent:
 def __init__(self,terms):self.terms=terms
 def __add__(self,other):
  if not isinstance(other,Laurent):other=Laurent({(0,0):other})
  out=self.terms.copy()
  for k,v in other.terms.items():out[k]=out.get(k,0)+v
  return Laurent({k:v for k,v in out.items() if v})
 __radd__=__add__
 def __neg__(self):return Laurent({k:-v for k,v in self.terms.items()})
 def __sub__(self,other):return self+-other
 def __rsub__(self,other):return other+-self
 def __mul__(self,other):
  if not isinstance(other,Laurent):return Laurent({k:v*other for k,v in self.terms.items()})
  out={}
  for (a,b),v in self.terms.items():
   for (c,d),u in other.terms.items():
    k=(a+c,b+d);out[k]=out.get(k,0)+v*u
  return Laurent({k:v for k,v in out.items() if v})
 __rmul__=__mul__
 def __pow__(self,n):
  if n==0:return Laurent({(0,0):1})
  if n<0:
   assert len(self.terms)==1
   (a,b),v=next(iter(self.terms.items()));return Laurent({(a*n,b*n):v**n})
  half=self**(n//2);out=half*half
  return out*self if n%2 else out


def coefficients(g,cutoff,digits=70):
 c=mp.mp.clone();c.dps=digits;g=c.mpf(g.numerator)/g.denominator if isinstance(g,F) else c.mpf(g)
 x=Laurent({(1,0):1});y=Laurent({(0,1):1})
 iv=[c.besseli(n,4*g*c.pi) for n in range(cutoff+1)];i1=iv[1];i2=iv[2]
 sx=Laurent({(-n,0):iv[n] for n in range(1,cutoff+1,2)})
 sy=Laurent({(0,-n):iv[n] for n in range(1,cutoff+1,2)})
 tx=Laurent({(-n,0):n*iv[n]/c.pi for n in range(2,cutoff+1,2)})
 ty=Laurent({(0,-n):n*iv[n]/c.pi for n in range(2,cutoff+1,2)})
 # dxy divided by I, a finite Laurent polynomial before the Jacobian series.
 p=(x**4-1)*(y**4-1)*i1*(2*g*g*sx**2*(x-y)**2*(x*y+1)**2+2*g*sx*(g*sy*(x+y)**2*(x*y-1)**2+2*x*y*(tx*(x-y)*(x*y+1)+ty*(x+y)*(x*y-1)))+x**2*y**2*ty**2)
 p+=2*g*(x**2+1)*(y**2+1)*i1**2*(x-y)*(x+y)*(1-x*y)*(x*y+1)*(g*sx*(x-y)*(x*y+1)-x*y*ty)
 p-=2*x*(x**2+1)*y*(y**2+1)*i2*sx*(x+y)*(x*y-1)*(g*sx*(x-y)*(x*y+1)+x*y*(tx-ty))*(1/c.pi)
 p=p*x**-5*y**-5*(g/(i1**3)) # g^2 / g from Jacobian
 out={}
 for (a,b),v in p.terms.items():
  for j in range(cutoff//2+1):
   ax=a-2*j
   if ax+b < -cutoff:continue # simultaneous alpha degree, before d/dx
   aa,bb=ax-1,b
   if abs(aa)+abs(bb)>cutoff:continue
   if aa<-1:aa=-aa-2
   if bb<-1:bb=-bb-2
   sign=1
   if aa<bb:aa,bb=bb,aa;sign=-1
   if (aa,bb)==(0,-1) or aa==bb:continue
   parity=(aa-bb)%4
   sine=1 if parity==1 else -1 if parity==3 else 0
   if not sine:continue
   key=(aa+1,bb+1)
   # dxy's I and G -> I*CJ multiply to -1.
   out[key]=out.get(key,c.zero)-sign*2*sine*ax*v
 return c,g,{k:v for k,v in out.items() if v},4*g*g*i2*i2/(c.pi*c.pi*i1*i1)


def problem(g,cutoff,digits=50):
 c,g,coef,base=coefficients(g,cutoff,max(70,digits+30))
 saved={k:c.nstr(v,c.dps) for k,v in coef.items()};gg=c.nstr(g,c.dps);cache={}
 def integrand(t,ctx):
  if ctx.dps>c.dps:raise ValueError('coefficient source precision exhausted')
  key=(ctx.prec,id(ctx))
  if key not in cache:cache[key]=({k:ctx.mpf(v) for k,v in saved.items()},ctx.mpf(gg))
  coefficients,g0=cache[key]
  if not t:return ctx.zero
  ns=set(n for pair in coefficients for n in pair);top=max(ns)
  if ctx.dps<=15:
   import numpy as np
   from scipy.special import jv
   if 'machine' not in cache:
    cache['machine']=(np.asarray(list(coefficients),dtype=int),np.asarray(list(coefficients.values()),dtype=float))
   indices,weights=cache['machine'];bs=jv(np.arange(top+1),2*float(g0)*float(t))
   return float(np.dot(weights,bs[indices[:,0]]*bs[indices[:,1]])*np.exp(-t)/(-np.expm1(-t))/t)
  # Two independently evaluated seeds; integer recurrence supplies remaining orders.
  argument=2*g0*t;b={top:ctx.besselj(top,argument),top+1:ctx.besselj(top+1,argument)}
  for n in range(top,0,-1):b[n-1]=2*n/argument*b[n]-b[n+1]
  return ctx.fsum(v*b[a]*b[b_] for (a,b_),v in coefficients.items())*ctx.exp(-t)/(-ctx.expm1(-t))/t
 return w.NumericFunction(integrand,precision='arbitrary'),w.approx(base,digits=digits),saved
