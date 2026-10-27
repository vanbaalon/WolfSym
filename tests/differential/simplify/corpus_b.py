"""Authored cases, part B (see corpus_a.py for the entry format; extra = dict with eq/samples for equation cases)."""
ABSFLOOR = [
 ("Abs[x]^2","x:R"), ("Abs[x]","x>0"), ("Abs[x]","x<0"), ("Abs[-x]","x:R"), ("Abs[x y]","x:R,y>0"), ("Abs[x]Abs[y]-Abs[x y]","x:R,y:R"),
 ("Abs[x^2]","x:R"), ("Abs[x^3]","x>0"), ("Abs[x^3]","x<0"), ("Abs[1/x]","x>0"), ("Abs[x]/x","x>0"), ("Abs[x]/x","x<0"), ("Abs[x]/x","x:R"),
 ("Abs[Exp[x]]","x:R"), ("Abs[Exp[I x]]","x:R"), ("Abs[Exp[x+I y]]","x:R,y:R"), ("Abs[x+1]","x>0"), ("Abs[x-1]","x>1"), ("Abs[x-1]","x<1"),
 ("Abs[x]-x","x>0"), ("Abs[x]+x","x<0"), ("Abs[x-y]","x>y"), ("Abs[x-y]+Abs[y-x]","x:R,y:R"), ("Abs[Abs[x]]","x:R"), ("Abs[Abs[x]-1]","x>1"),
 ("Abs[Sqrt[x]]","x>0"), ("Abs[z]^2-z Conjugate[z]","z:C"), ("Abs[z Conjugate[z]]","z:C"), ("Abs[Conjugate[z]]","z:C"), ("Abs[I z]","z:C"),
 ("Sign[x]","x>0"), ("Sign[x]","x<0"), ("Sign[x]^2","x>0"), ("Sign[x] Abs[x]","x:R"), ("Sign[x^2]","x:R,x>0"), ("Sign[-x]","x>0"),
 ("Sign[x y]","x>0,y<0"), ("Sign[Exp[x]]","x:R"), ("Sign[x]Sign[x]","x<0"), ("Sign[Abs[x]+1]","x:R"),
 ("Floor[n]","n:Z"), ("Ceiling[n]","n:Z"), ("Floor[n+1/2]","n:Z"), ("Floor[n+x]-n","n:Z,x:R"), ("Ceiling[n+x]-n","n:Z,x:R"), ("Floor[x+n]-Floor[x]","n:Z,x:R"),
 ("Floor[-n]","n:Z"), ("Floor[2 n]","n:Z"), ("Floor[n/1]","n:Z"), ("Ceiling[-x]+Floor[x]","x:R"), ("Floor[x]-x","x:R,x>0,x<1"),
 ("FractionalPart[n]","n:Z"), ("FractionalPart[n+x]-FractionalPart[x]","n:Z,x:R"), ("FractionalPart[x]","x>0,x<1"), ("x-FractionalPart[x]","x>0,x<1"),
 ("Round[n]","n:Z"), ("Round[n+x]-n","n:Z,x>0,x<1/2"), ("Mod[n,1]","n:Z"), ("Mod[n+3,3]-Mod[n,3]","n:Z"), ("Mod[x,1]-FractionalPart[x]","x>0"),
 ("(-1)^n (-1)^n","n:Z"), ("(-1)^(2 n)","n:Z"), ("(-1)^(n+1)+(-1)^n","n:Z"), ("Cos[n Pi]-(-1)^n","n:Z"), ("Sin[n Pi/2]^2+Cos[n Pi/2]^2","n:Z"),
 ("Max[x,y]+Min[x,y]-x-y","x:R,y:R"), ("Max[x,x+1]","x:R"), ("Min[x,x+1]","x:R"), ("Max[x,y]","x>y"), ("Min[Abs[x],x]","x>0"), ("Max[x,y]-Min[x,y]-Abs[x-y]","x:R,y:R"),
 ("UnitStep[x]","x>0"), ("UnitStep[x]","x<0"),
 ("Re[x]","x:R"), ("Im[x]","x:R"), ("Conjugate[x]","x:R"), ("Re[x+I y]","x:R,y:R"), ("Im[x+I y]","x:R,y:R"), ("Conjugate[x+I y]-x+I y","x:R,y:R"),
 ("Re[Exp[I x]]","x:R"), ("Im[Exp[I x]]","x:R"), ("Re[z]^2+Im[z]^2-Abs[z]^2","z:C"), ("z+Conjugate[z]-2 Re[z]","z:C"), ("Arg[x]","x>0"), ("Arg[x]","x<0"),
]
GAMMA = [
 ("Gamma[x+1]/Gamma[x]",), ("Gamma[x+2]/Gamma[x]",), ("Gamma[x+3]/Gamma[x]",), ("Gamma[x]/Gamma[x+1]",), ("Gamma[x-1]/Gamma[x+1]",),
 ("Gamma[x+2]/Gamma[x+1]",), ("Gamma[x+1]/(x Gamma[x])",), ("Gamma[n+1]/Gamma[n]","n>0"), ("Gamma[n+1]/n!","n:P"), ("(n+1)!/n!","n:P"),
 ("(n+2)!/n!","n:P"), ("n!/(n-1)!","n:P"), ("(2 n)!/(2 n-1)!","n:P"), ("(n+1)!-n n!-n!","n:P"), ("n!/(n+1)!","n:P"),
 ("Binomial[n,k]/Binomial[n,k-1]","n:P,k:P,k<n"), ("Binomial[n+1,k]-Binomial[n,k]-Binomial[n,k-1]","n:P,k:P"), ("Binomial[n,1]","n:P"), ("Binomial[n,2]","n:P"),
 ("Binomial[n,n-1]","n:P"), ("Binomial[n,k]-Binomial[n,n-k]","n:P,k:P,k<n"), ("Binomial[2 n,n]/Binomial[2 n-2,n-1]","n:P"),
 ("Pochhammer[x,2]",), ("Pochhammer[x,3]/Pochhammer[x,2]",), ("Pochhammer[x,n+1]/Pochhammer[x,n]","n:P"), ("Pochhammer[x+1,n]/Pochhammer[x,n]","n:P"),
 ("Pochhammer[x,3]-x(x+1)(x+2)",), ("Pochhammer[1,n]-n!","n:P"), ("Pochhammer[x,n]-Gamma[x+n]/Gamma[x]","x>0,n:P"), ("Pochhammer[x,2]/x",),
 ("Pochhammer[1/2,n]/Pochhammer[3/2,n]","n:P"), ("Pochhammer[x,-1]",), ("Pochhammer[x,2]/Pochhammer[x+1,1]",),
 ("Beta[a,b]-Gamma[a]Gamma[b]/Gamma[a+b]","a>0,b>0"), ("Beta[a,b+1]/Beta[a,b]","a>0,b>0"), ("Beta[a+1,b]/Beta[a,b]","a>0,b>0"),
 ("Beta[a,b]-Beta[b,a]","a>0,b>0"), ("Beta[a,1]","a>0"), ("Beta[1,b]","b>0"), ("Beta[a+1,b]+Beta[a,b+1]-Beta[a,b]","a>0,b>0"),
 ("Gamma[1/2]^2",), ("Gamma[3/2]/Gamma[1/2]",), ("Gamma[5/2]/Gamma[1/2]",), ("Gamma[1/2+n]/Gamma[1/2]","n:P"), ("Gamma[x]Gamma[1-x]-Pi/Sin[Pi x]","x>0,x<1"),
 ("Gamma[x]Gamma[x+1/2]-2^(1-2 x) Sqrt[Pi] Gamma[2 x]","x>0"), ("Gamma[2 x]/(Gamma[x]Gamma[x+1/2])","x>0"), ("Gamma[1+x]Gamma[1-x]-Pi x/Sin[Pi x]","x>0,x<1"),
 ("Gamma[x+1]^2/Gamma[x]^2",), ("Gamma[x]Gamma[x+1]/Gamma[x+2]",), ("Gamma[a+1]Gamma[b]/(Gamma[a]Gamma[b+1])","a>0,b>0"),
 ("Gamma[n+1/2]/Gamma[n]","n:P"), ("Gamma[n+1/2]Gamma[n]","n:P"),
 ("PolyGamma[0,x+1]-PolyGamma[0,x]","x>0"), ("PolyGamma[1,x+1]-PolyGamma[1,x]","x>0"), ("HarmonicNumber[n+1]-HarmonicNumber[n]","n:P"),
 ("Factorial2[n]Factorial2[n-1]-n!","n:P"), ("Gamma[x,0]-Gamma[x]","x>0"),
]
SPECIAL = [
 ("Sin[Pi/6]",), ("Cos[Pi/6]",), ("Tan[Pi/3]",), ("Sin[Pi/4]Cos[Pi/4]",), ("Cos[Pi/7]+Cos[3 Pi/7]+Cos[5 Pi/7]",), ("Sin[Pi/5]^2+Sin[2 Pi/5]^2",),
 ("Cos[Pi/5]-Cos[2 Pi/5]",), ("Cos[2 Pi/5]",), ("Sin[Pi/15]",), ("Cos[Pi/9]Cos[2 Pi/9]Cos[4 Pi/9]",), ("Tan[Pi/12]",), ("Sin[75 Degree]",),
 ("Cos[Degree 36]",), ("Sin[Pi/24]^2",), ("Tan[Pi/5]Tan[2 Pi/5]",), ("Sin[Pi/7]Sin[2 Pi/7]Sin[3 Pi/7]",),
 ("ArcSin[1/2]",), ("ArcCos[Sqrt[3]/2]",), ("ArcTan[Sqrt[3]]",), ("ArcTan[1]",), ("ArcSin[Sqrt[2]/2]",), ("ArcCos[-1/2]",), ("ArcTan[-1/Sqrt[3]]",),
 ("ArcSin[Sin[1]]",), ("ArcCos[Cos[2]]",), ("ArcTan[Tan[1]]",), ("ArcSin[Sin[4]]",), ("ArcCos[Cos[4]]",),
 ("Gamma[1/2]",), ("Gamma[7/2]",), ("Gamma[-1/2]",), ("Gamma[1/3]Gamma[2/3]",), ("Gamma[1/4]Gamma[3/4]",), ("Gamma[1/6]Gamma[5/6]",),
 ("Zeta[2]",), ("Zeta[4]",), ("Zeta[6]/Zeta[2]",), ("Zeta[-1]",), ("Zeta[0]",), ("Zeta[-3]",), ("Zeta[2]/Pi^2",), ("Zeta[4]/Zeta[2]^2",),
 ("PolyGamma[0,1]",), ("PolyGamma[0,1/2]",), ("PolyGamma[1,1]",), ("PolyGamma[1,1/2]",), ("PolyGamma[0,2]",), ("HarmonicNumber[4]",),
 ("LambertW[0]",), ("LambertW[E]",), ("LambertW[-1/E]",), ("LambertW[x Exp[x]]","x>0"), ("Exp[LambertW[x]]-x/LambertW[x]","x>0"),
 ("Erf[0]",), ("Erf[-x]","x>0"), ("Erf[x]+Erfc[x]",), ("Erfc[-x]+Erfc[x]",), ("BesselJ[1/2,x]-Sqrt[2/(Pi x)] Sin[x]","x>0"),
 ("BesselJ[-1/2,x]-Sqrt[2/(Pi x)] Cos[x]","x>0"), ("BesselJ[0,0]",), ("BesselI[1/2,x]-Sqrt[2/(Pi x)] Sinh[x]","x>0"), ("Binomial[10,3]",), ("Fibonacci[10]",),
 ("Exp[Log[2]/2]",), ("Log[E^3]",), ("E^Log[3]",), ("Sinh[Log[2]]",), ("Cosh[Log[3]]",), ("Tanh[Log[2]]",), ("ArcSinh[1]",), ("Cosh[ArcSinh[1]]",),
 ("Sqrt[1-Cos[Pi/3]]",), ("Cos[ArcTan[2]]",), ("Sin[2 ArcTan[2]]",), ("Cos[2 ArcCos[1/3]]",), ("Sin[ArcSin[1/3]+ArcCos[1/3]]",),
 ("GoldenRatio^2-GoldenRatio-1",), ("GoldenRatio^3-2 GoldenRatio",), ("1/GoldenRatio-GoldenRatio+1",),
]
# modulo equations: (expr, assume-neutral, mode, {"eq_mma":..., "eq_ws":..., "samples": python lambda text})
S_PI3 = "lambda R: {'x': R.choice([1,-1])*mp.pi/3+2*mp.pi*R.randint(-2,2)}"
S_CIRCLE = "lambda R: (lambda t: {'x': mp.cos(t), 'y': mp.sin(t)})(mp.mpf(R.uniform(0,6.28)))"
S_CIRCLE_Z = "lambda R: (lambda t: {'x': mp.cos(t), 'y': mp.sin(t), 'z': mp.mpf(R.uniform(-2,2))})(mp.mpf(R.uniform(0,6.28)))"
S_SQ2 = "lambda R: {'x': R.choice([1,-1])*mp.sqrt(2)}"
S_GOLD = "lambda R: {'x': R.choice([(1+mp.sqrt(5))/2,(1-mp.sqrt(5))/2])}"
S_XYSUM = "lambda R: (lambda x: {'x': x, 'y': 3-x})(mp.mpf(R.uniform(-3,3)))"
S_XYPROD = "lambda R: (lambda x: {'x': x, 'y': 2/x})(mp.mpf(R.uniform(0.3,3)))"
S_MASS = "lambda R: (lambda m,p: {'m': m, 'p': p, 'en': mp.sqrt(m**2+p**2)})(mp.mpf(R.uniform(0.3,2)), mp.mpf(R.uniform(0.3,2)))"
S_LIGHT = "lambda R: (lambda b: {'b': b, 'g': 1/mp.sqrt(1-b**2)})(mp.mpf(R.uniform(0.05,0.95)))"
S_MAND = "lambda R: (lambda s,t: {'s': s, 't': t, 'u': 4-s-t})(mp.mpf(R.uniform(-3,3)), mp.mpf(R.uniform(-3,3)))"
S_PYTH = "lambda R: (lambda a,b: {'a': a, 'b': b, 'c': mp.sqrt(a**2+b**2)})(mp.mpf(R.uniform(0.3,3)), mp.mpf(R.uniform(0.3,3)))"
S_EXPLOG = "lambda R: (lambda t: {'x': t, 'y': mp.exp(t)})(mp.mpf(R.uniform(-2,2)))"
S_DEG = "lambda R: (lambda a: {'a': a, 'b': 2*a})(mp.mpf(R.uniform(-3,3)))"
S_COSHSINH = "lambda R: (lambda t: {'x': mp.cosh(t), 'y': mp.sinh(t)})(mp.mpf(R.uniform(-2,2)))"
S_CUBE = "lambda R: {'x': R.choice([1, mp.exp(2j*mp.pi/3), mp.exp(-2j*mp.pi/3)])}"
S_TAN2 = "lambda R: (lambda t: {'x': mp.tan(t), 'y': t})(mp.mpf(R.uniform(-1.2,1.2)))"
EQUATIONS = [
 ("Sin[x]^2", "Cos[x]==1/2", S_PI3, "Sin[x]^2"), ("Sin[x]^2+Cos[x]^4", "Cos[x]==1/2", S_PI3),
 ("Cos[2 x]", "Cos[x]==1/2", S_PI3), ("Tan[x]^2", "Cos[x]==1/2", S_PI3),
 ("x^2+y", "x^2+y^2==1", S_CIRCLE), ("x^4+y^4+2 x^2 y^2", "x^2+y^2==1", S_CIRCLE), ("x^3+x y^2", "x^2+y^2==1", S_CIRCLE),
 ("(x+y)^2-2 x y", "x^2+y^2==1", S_CIRCLE), ("1/(x^2+y^2)", "x^2+y^2==1", S_CIRCLE), ("Sqrt[x^2+y^2]", "x^2+y^2==1", S_CIRCLE),
 ("x^2+y^2+z^2", "x^2+y^2==1", S_CIRCLE_Z), ("x^3+3 x", "x^2==2", S_SQ2), ("x^4", "x^2==2", S_SQ2), ("1/x", "x^2==2", S_SQ2),
 ("x^2", "x^2-x-1==0", S_GOLD), ("x^3", "x^2-x-1==0", S_GOLD), ("x^5", "x^2-x-1==0", S_GOLD), ("1/x", "x^2-x-1==0", S_GOLD), ("x^4-3 x^2-x", "x^2-x-1==0", S_GOLD),
 ("x^2+y^2", "x+y==3", S_XYSUM), ("x^3+y^3", "x+y==3", S_XYSUM), ("(x-y)^2", "x y==2", S_XYPROD), ("x^2+y^2", "x y==2", S_XYPROD), ("1/x+1/y", "x y==2", S_XYPROD),
 ("Log[y]-x", "y==Exp[x]", S_EXPLOG), ("y^2", "y==Exp[x]", S_EXPLOG), ("Cosh[x]^2-Sinh[x]^2", "x^2-y^2==1", S_COSHSINH),
 ("en^2-p^2", "en^2==m^2+p^2", S_MASS), ("(en-p)(en+p)", "en^2==m^2+p^2", S_MASS), ("(en^2-p^2)/m^2", "en^2==m^2+p^2", S_MASS),
 ("1-b^2", "g^2(1-b^2)==1", S_LIGHT), ("g^2 b^2", "g^2(1-b^2)==1", S_LIGHT), ("g^2-g^2 b^2", "g^2(1-b^2)==1", S_LIGHT),
 ("s+t+u", "s+t+u==4", S_MAND), ("u^2-s^2-t^2-2 s t", "s+t+u==4", S_MAND), ("c^2-a^2-b^2", "c^2==a^2+b^2", S_PYTH), ("(a^2+b^2)/c^2", "c^2==a^2+b^2", S_PYTH),
 ("b-2 a", "b==2 a", S_DEG), ("Sin[b]-2 Sin[a] Cos[a]", "b==2 a", S_DEG), ("x^3", "x^3==1", S_CUBE), ("x^4+x^2+x", "x^3==1", S_CUBE), ("x^2+x+1", "x^3==1", S_CUBE),
]
