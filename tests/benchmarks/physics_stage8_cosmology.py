"""Labelled leading-q block reduction of the source's region-1 nested integral.

Q=2, Qhat=0 and matched Liouville external weights give combined holomorphic
prefactor (16q)^(P^2+p^2)/(z(1-z) theta3(q)^4). Set P=p=1/2 and H=1
(the leading elliptic block), and eps=1/10. This is not the full wavefunction.
"""
from fractions import Fraction as F
import wolfsymb as w

def density(x,y,ctx):
 z=x+ctx.j*y
 if ctx.dps<=15:
  from scipy.special import elliprf
  k=complex(elliprf(0,1-z,1));kc=complex(elliprf(0,z,1))
 else:k=ctx.ellipk(z);kc=ctx.ellipk(1-z)
 q=ctx.exp(-ctx.pi*kc/k)
 return 32*abs(q)/abs(z*(1-z))**2*(ctx.pi/(2*abs(k)))**4

def problem(square=False):
 x,y=w.symbols('cx cy')
 if not square:return w.NumericFunction(density,dimension=2,precision='arbitrary'),((x,F(1,10),F(1,2)),(y,0,w.sqrt(2*x-x*x)))
 def square_density(u,v,ctx):
  x=ctx.mpf(1)/10+ctx.mpf(2)/5*u;height=ctx.sqrt(2*x-x*x)
  return density(x,height*v,ctx)*ctx.mpf(2)/5*height
 return w.NumericFunction(square_density,dimension=2,precision='arbitrary'),((x,0,1),(y,0,1))
