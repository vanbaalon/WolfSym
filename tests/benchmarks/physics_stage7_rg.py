"""Authored, reviewed arithmetic transcription of the 20-state RG flow.

Source: arXiv:2507.18304 RG-flow-Integration_v2.nb (manifest alongside this file).
Never executes downloaded notebook cells. Preserves its t=log(mu), coupling order,
Planck switch, Fg/Fy, initial state and the printed PMNS betaN term (see report).
The useful benchmark is a short UV window with the original stop predicate
explicitly disabled: that predicate is already true at the original initial state.
"""
from fractions import Fraction as F
import wolfsymb as w
NAMES=('yu','yd','yc','ys','yt','yb','ye','ynu1','ymu','ynu2','ytau','ynu3','W','X','Y','Z','P','M','No','S')
FG=F(9749,10**6);FY=-F(327,10**6)

def original_initial():
 return [F(5864,10**47),F(2393,10**8),F(2197,10**44),F(1217,10**7),F(458839,10**41),
         4*w.pi*w.sqrt(w.number(2*FY/9+5*FG/369)),F(16836,10**133),F(19075,10**32),
         F(35465,10**131),F(9422,10**29),F(6022,10**129),F(54735,10**29),
         F(29101178,10**8),F(863112,10**8),F(3814289,10**9),F(69654997,10**8),
         F(37986,10**5),F(67799,10**5),F(30041,10**5),F(9761,10**5)]

def mixing(up,down,mix,ctx,pmns=False):
 a,b,c=[x*x for x in up];d,e,f=[x*x for x in down];W,X,Y,Z=mix
 q=ctx.mpf(1)/2
 common=W*(1-X)+X-(1-Y)*(1-Z)
 w=(a+b)/(b-a)*((e-f)*W*Y+(f-d)*q*common)+(b+c)/(b-c)*((e-f)*W*(1-Y-W)+(f-d)*q*((1-Y)*(1-Z)-X-W*(1-X-2*Z)))
 w+=(d+e)/(e-d)*((b-c)*W*Z+(c-a)*q*common)+(e+f)/(e-f)*((b-c)*W*(1-Z-W)+(c-a)*q*((1-Y)*(1-Z)-X-W*(1-X-2*Y)))
 x=(a+b)/(a-b)*((d-f)*X*Z+(f-e)*q*common)+(a+c)/(a-c)*((d-f)*X*(1-X-Z)+(f-e)*q*((1-Z)*(1-Y)-X*(1-2*Y)-W*(1-X)))
 x+=(d+e)/(d-e)*((a-c)*X*Y+(c-b)*q*common)+(d+f)/(d-f)*((a-c)*X*(1-X-Y)+(c-b)*q*((1-Z)*(1-Y)-X*(1-2*Z)-W*(1-X)))
 y=(a+b)/(a-b)*((f-d)*q*common+(e-f)*Y*W)+(a+c)/(a-c)*((f-d)*q*((1-Y)*(1-Z)-W*(1-X)-X*(1-2*Y))+(e-f)*Y*(1-Y-(X if pmns else W)))
 y+=(d+e)/(e-d)*((a-c)*X*Y+(c-b)*q*common)+(e+f)/(e-f)*((a-c)*Y*(1-X-Y)+(b-c)*q*(W*(1-X-2*Y)+X-(1-Z)*(1-Y)))
 z=(a+b)/(b-a)*((d-f)*X*Z+(f-e)*q*common)+(b+c)/(b-c)*((d-f)*Z*(1-X-Z)+(e-f)*q*(W*(1-X-2*Z)+X-(1-Y)*(1-Z)))
 z+=(d+e)/(d-e)*((a-c)*q*((1-Y)*(1-Z)-X-W*(1-X))+(b-c)*Z*W)+(d+f)/(d-f)*((c-a)*q*((1-Z)*(1-Y)-W*(1-X)-X*(1-2*Z))+(b-c)*Z*(1-Z-W))
 return [-3*v/(16*ctx.pi**2) for v in (w,x,y,z)]

def gauge(t,ctx):
 fg=ctx.mpf(9749)/10**6;tp=ctx.log(10**19);tm=ctx.log(171);pi=ctx.pi
 gy2=16*pi*pi*fg/(ctx.mpf(41)/6)
 if t<tp:gy2=1/(1/gy2-(ctx.mpf(41)/6)*(t-tp)/(8*pi*pi))
 result=[ctx.sqrt(gy2)]
 for beta,g in [(-ctx.mpf(19)/6,ctx.mpf(64765)/10**5),(-7,ctx.mpf(11618)/10**4)]:
  q=1/g**2-beta*(min(t,tp)-tm)/(8*pi*pi)
  if t>tp:
   # Stable reciprocal form avoids exp(+1168) overflow at the UV endpoint.
   r=ctx.exp(-2*fg*(t-tp));qinv=r/(q-beta/(16*pi*pi*fg)*(1-r));result.append(ctx.sqrt(qinv))
  else:result.append(1/ctx.sqrt(q))
 return result

def beta(t,y,ctx,gauge_values=None,gravity=None):
 up=y[0:6:2];down=y[1:6:2];lepton=y[6:12:2];nu=y[7:12:2];W,X,Y,Z=y[12:16];P,M,N,S=y[16:20]
 ck=[[X,Y,1-X-Y],[Z,W,1-Z-W],[1-X-Z,1-Y-W,W+X+Y+Z-1]]
 pm=[[M,N,1-M-N],[S,P,1-S-P],[1-M-S,1-N-P,P+M+N+S-1]]
 gy,g2,g3=gauge(t,ctx) if gauge_values is None else gauge_values;q=ctx.mpf(3)/2
 fy=(-ctx.mpf(327)/10**6 if t>=ctx.log(10**19) else 0) if gravity is None else gravity
 trace=3*sum(x*x for x in up+down)+sum(x*x for x in lepton+nu)
 def group(left,right,matrix,charge,strong):
  return [x*(trace-charge*gy*gy-ctx.mpf(9)/4*g2*g2-strong*g3*g3+q*x*x-q*sum(matrix[i][j]*right[j]**2 for j in range(3)))/(16*ctx.pi**2)-fy*x for i,x in enumerate(left)]
 a=group(up,down,ck,ctx.mpf(17)/12,8);b=group(down,up,list(zip(*ck)),ctx.mpf(5)/12,8)
 e=group(lepton,nu,pm,ctx.mpf(15)/4,0);n=group(nu,lepton,list(zip(*pm)),ctx.mpf(3)/4,0)
 out=[v for pair in zip(a,b) for v in pair]+[v for pair in zip(e,n) for v in pair]
 return out+mixing(up,down,[W,X,Y,Z],ctx)+mixing(lepton,nu,[P,M,N,S],ctx,True)

def problem(digits=15):
 from wolfsymb.numerics.values import scalar
 # Frozen scales are exact input expressions; evaluate them in the callback's
 # current context, including the elevated Taylor differentiation precision.
 exact=original_initial();cached={}
 def scales(ctx):
  key=(ctx.prec,id(ctx))
  if key not in cached:
   vals=[ctx.zero if i==5 else scalar(x,ctx) for i,x in enumerate(exact)]
   vals[5]=4*ctx.pi*ctx.sqrt(2*(-ctx.mpf(327)/10**6)/9+5*(ctx.mpf(9749)/10**6)/369)
   cached[key]=vals
  return cached[key]
 def rhs(t,z,ctx):
  s=scales(ctx);return [v/a for v,a in zip(beta(t,[a*b for a,b in zip(z,s)],ctx),s)]
 return w.ODESystem(rhs,dimension=20,precision='arbitrary')


def uv_problem():
 """Twenty-state UV reduction: g_y fixed; g2=g3=0; original Yukawa/mixing RHS.

 At t=60000, omitted g2^2/g3^2 are below 1e-500. The short window and
 disabled original stop condition are explicit changes, not a full-flow claim.
 """
 class Symbolic:
  pi=w.pi
  @staticmethod
  def mpf(x):return w.number(x)
 time=w.symbol('rgTime');states=w.symbols(' '.join('rg'+str(i) for i in range(20)))
 scales=[w.number(x) for x in original_initial()]
 rhs=beta(time,[a*b for a,b in zip(states,scales)],Symbolic(),[4*w.pi*w.sqrt(w.number(6*FG/41)),0,0],w.number(FY))
 return w.ODESystem([v/s for v,s in zip(rhs,scales)],states,time)
