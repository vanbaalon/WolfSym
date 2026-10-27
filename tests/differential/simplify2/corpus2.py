"""Corpus 2: harder, authored FullSimplify-style cases (physics-paper analogues; no downloaded notebook was opened).
Entry format as in ../simplify/corpus_a.py: (expr_mma, assume, mode) with assume in the mini-language of simlib.py
('x>0,y:R,...'); mode 'S' or 'F' is optional (default: F when a special function appears).
Modulo cases: (expr_mma, equations_mma, sampler_source) with the sampler producing points on the solution set."""

RADICALS = [
 ("Sqrt[a+2 Sqrt[a-1]]", "a>1", "S"), ("Sqrt[a-2 Sqrt[a-1]]", "a>2", "S"), ("Sqrt[2 x+2 Sqrt[x^2-1]]", "x>1", "S"),
 ("Sqrt[x+Sqrt[x^2-1]]", "x>1", "F"), ("Sqrt[a+b+2 Sqrt[a b]]", "a>0,b>0", "S"), ("Sqrt[a+b-2 Sqrt[a b]]", "a>b,b>0,a>0", "S"),
 ("(Sqrt[a+1]+Sqrt[a-1])^2", "a>1", "S"), ("(Sqrt[a+1]-Sqrt[a-1])(Sqrt[a+1]+Sqrt[a-1])", "a>1", "S"),
 ("1/(Sqrt[a+1]+Sqrt[a])", "a>0", "S"), ("Sqrt[x+2 Sqrt[x-1]]+Sqrt[x-2 Sqrt[x-1]]", "x>2", "S"),
 ("(a+Sqrt[a^2-b^2])(a-Sqrt[a^2-b^2])", "a>b,b>0,a>0", "S"), ("Sqrt[(a+Sqrt[a^2-b^2])/2]+Sqrt[(a-Sqrt[a^2-b^2])/2]", "a>b,b>0,a>0", "F"),
 ("(Sqrt[a]+Sqrt[b])/(Sqrt[a]-Sqrt[b])-(a+b+2 Sqrt[a b])/(a-b)", "a>b,b>0,a>0", "S"), ("Sqrt[2] Sqrt[4+Sqrt[15]]", "", "S"),
 ("Sqrt[(5+Sqrt[21])/2]", "", "S"), ("(2+Sqrt[5])^(1/3)-(Sqrt[5]-2)^(1/3)", "", "F"), ("(7+5 Sqrt[2])^(1/3)", "", "F"),
 ("(26+15 Sqrt[3])^(1/3)", "", "F"), ("Sqrt[a^2+2 a Sqrt[b]+b]", "a>0,b>0", "S"), ("Sqrt[x]/Sqrt[x+1]-Sqrt[x/(x+1)]", "x>0", "S"),
 ("Sqrt[1+x]Sqrt[1-x]-Sqrt[1-x^2]", "x>-1,x<1", "S"), ("(Sqrt[x+1]-1)/(Sqrt[x+1]+1)-(x+2-2 Sqrt[x+1])/x", "x>0", "S"),
 ("Sqrt[(1+x)/(1-x)]+Sqrt[(1-x)/(1+x)]-2/Sqrt[1-x^2]", "x>-1,x<1", "S"),
 ("Sqrt[x^2+2 x y+y^2]/(x+y)", "x>0,y>0", "S"),
]
TRIGRAT = [
 ("(1-Cos[2 x])/(1+Cos[2 x])", "x:R", "S"), ("Sin[2 x]/(1+Cos[2 x])", "x:R", "S"), ("(Sin[x]+Sin[3 x])/(Cos[x]+Cos[3 x])", "x:R", "S"),
 ("(Sin[a+b]+Sin[a-b])/(Cos[a+b]+Cos[a-b])", "a:R,b:R", "S"), ("Cos[a]^2-Sin[b]^2-Cos[a+b] Cos[a-b]", "a:R,b:R", "S"),
 ("(Cos[x]-Cos[3 x])/(Sin[3 x]-Sin[x])", "x:R", "S"), ("Sin[x]^4-Cos[x]^4+Cos[2 x]", "x:R", "S"), ("Tan[x]+Cot[x]", "x:R", "S"),
 ("Cot[x]-Tan[x]", "x:R", "S"), ("1/(1-Sin[x])+1/(1+Sin[x])", "x:R", "S"), ("Sinh[a+b] Sinh[a-b]-Sinh[a]^2+Sinh[b]^2", "a:R,b:R", "S"),
 ("(Cosh[2 x]-1)/(Cosh[2 x]+1)", "x:R", "S"), ("(Tanh[a]+Tanh[b])/(1+Tanh[a] Tanh[b])", "a:R,b:R", "S"),
 ("(1-Tanh[x]^2)/(1+Tanh[x]^2)", "x:R", "S"), ("2 Tanh[x]/(1+Tanh[x]^2)", "x:R", "S"), ("Cos[x]^3 Sin[x]-Sin[x]^3 Cos[x]", "x:R", "S"),
 ("Cos[x]^4+Sin[x]^4", "x:R", "S"), ("Sin[x]^2 Cos[x]^2", "x:R", "S"), ("Sin[x]/(1+Cos[x])+(1+Cos[x])/Sin[x]", "x:R", "S"),
 ("Sin[x]^2/(1-Cos[x])", "x:R", "S"), ("Cos[x]/(1-Sin[x])-(1+Sin[x])/Cos[x]", "x:R", "S"),
 ("Cosh[x]^2 Sinh[y]^2-Sinh[x]^2 Cosh[y]^2", "x:R,y:R", "S"), ("Cos[2 a]/(Cos[a]-Sin[a])", "a:R", "S"),
 ("(Sin[a]+Sin[b])^2+(Cos[a]+Cos[b])^2", "a:R,b:R", "S"), ("(Cos[x]+I Sin[x])^n-Cos[n x]-I Sin[n x]", "x:R,n:Z", "F"),
 ("Sin[x]^6+Cos[x]^6+3 Sin[x]^2 Cos[x]^2", "x:R", "S"), ("(Tan[a]-Tan[b])/(Tan[a]+Tan[b])-Sin[a-b]/Sin[a+b]", "a:R,b:R", "S"),
]
GAMMA = [
 ("Gamma[n+2]/Gamma[n]", "", "F"), ("Gamma[n+1]^2/(Gamma[n] Gamma[n+2])", "", "F"), ("Pochhammer[a,n+1]/Pochhammer[a,n]", "n:P", "F"),
 ("Gamma[a+n]/Gamma[a]-Pochhammer[a,n]", "n:P", "F"), ("Beta[a+1,b]/Beta[a,b]", "a>0,b>0", "F"), ("Beta[a,b+1]+Beta[a+1,b]-Beta[a,b]", "a>0,b>0", "F"),
 ("Binomial[n+1,k]-Binomial[n,k]-Binomial[n,k-1]", "n:P,k:P", "F"), ("Binomial[n,k]/Binomial[n,k-1]", "n:P,k:P,k<n", "F"),
 ("Gamma[z] Gamma[1-z] Sin[Pi z]/Pi", "z>0,z<1", "F"), ("Gamma[1/2+z] Gamma[1/2-z] Cos[Pi z]/Pi", "z>-1/2,z<1/2", "F"),
 ("Gamma[2 z]-2^(2 z-1) Gamma[z] Gamma[z+1/2]/Sqrt[Pi]", "z>0", "F"), ("Gamma[n+1]/(n Gamma[n])", "n>0", "F"),
 ("Factorial[n+1]/Factorial[n-1]", "n:P", "F"), ("Gamma[x+1/2] Gamma[x]/Gamma[2 x]", "x>0", "F"), ("Gamma[a+1] Gamma[b+1]/Gamma[a+b+2]", "a>0,b>0", "F"),
 ("Gamma[a+2] Gamma[a-1]/(Gamma[a] Gamma[a+1])", "a>1", "F"), ("PolyGamma[0,n+1]-PolyGamma[0,n]", "n>0", "F"),
 ("PolyGamma[1,x+1]-PolyGamma[1,x]", "x>0", "F"), ("Pochhammer[x,3]/Pochhammer[x,2]", "x>0", "F"),
 ("Gamma[n+1/2]/Gamma[n]", "n>0", "F"), ("Gamma[3/2+n]/Gamma[1/2+n]", "n>0", "F"), ("Pochhammer[a,n] Pochhammer[a+n,m]-Pochhammer[a,n+m]", "n:P,m:P,a>0", "F"),
 ("Gamma[x+3]/Gamma[x+1]-x^2-3 x-2", "x>0", "F"), ("Gamma[1-eps]Gamma[1+eps]/(Pi eps/Sin[Pi eps])", "eps>0,eps<1/2", "F"),
 ("Gamma[1+eps]/Gamma[1-eps]*Gamma[1-eps]/Gamma[1+eps]", "eps>0,eps<1/2", "F"),
]
POLYZETA = [
 ("PolyLog[2,1/2]", "", "F"), ("PolyLog[2,-1]", "", "F"), ("PolyLog[2,x]+PolyLog[2,1-x]+Log[x] Log[1-x]-Pi^2/6", "x>0,x<1", "F"),
 ("PolyLog[2,x]+PolyLog[2,-x]-PolyLog[2,x^2]/2", "x>0,x<1", "F"), ("PolyLog[2,-x]+PolyLog[2,-1/x]+Pi^2/6+Log[x]^2/2", "x>0", "F"),
 ("PolyLog[3,1]/Zeta[3]", "", "F"), ("Zeta[2]^2/Zeta[4]", "", "F"), ("Zeta[6]/Zeta[2]^3", "", "F"), ("DirichletEta[2]-Zeta[2]/2", "", "F"),
 ("PolyLog[1,x]+Log[1-x]", "x>0,x<1", "F"), ("PolyLog[0,x]-x/(1-x)", "x>0,x<1", "F"), ("PolyLog[-1,x]-x/(1-x)^2", "x>0,x<1", "F"),
 ("HurwitzZeta[2,x]-HurwitzZeta[2,x+1]-1/x^2", "x>0", "F"), ("PolyGamma[0,1/2]+EulerGamma+2 Log[2]", "", "F"), ("PolyGamma[2,1]+2 Zeta[3]", "", "F"),
 ("PolyGamma[1,1]-Zeta[2]", "", "F"), ("PolyLog[2,1/2]+Log[2]^2/2-Pi^2/12", "", "F"), ("Zeta[-1]+1/12", "", "F"),
 ("Zeta[0]+1/2", "", "F"), ("PolyLog[2,x]-PolyLog[2,1-x]+Log[x] Log[1-x]-2 PolyLog[2,x]+Pi^2/6", "x>0,x<1", "F"),
]
LOGEXP = [
 ("Log[a b]-Log[a]-Log[b]", "a>0,b>0", "S"), ("Log[Sqrt[a] b^2]-Log[a]/2-2 Log[b]", "a>0,b>0", "S"), ("Exp[Log[a]/2] Exp[Log[b]/2]-Sqrt[a b]", "a>0,b>0", "S"),
 ("Log[Exp[x]]", "x:R", "S"), ("Log[1-a]-Log[1+a]+2 ArcTanh[a]", "a>0,a<1", "F"), ("Log[(1+a)/(1-a)]/2-ArcTanh[a]", "a>0,a<1", "F"),
 ("Log[(1+Sqrt[1-a^2])/a]-ArcCosh[1/a]", "a>0,a<1", "F"), ("Log[x+Sqrt[x^2+1]]-ArcSinh[x]", "x>0", "F"), ("Log[x+Sqrt[x^2-1]]-ArcCosh[x]", "x>1", "F"),
 ("Exp[a Log[x]]", "x>0,a:R", "S"), ("(x^a)^b", "x>0,a:R,b:R", "S"), ("Log[x^a]", "x>0,a:R", "S"), ("a^Log[b]-b^Log[a]", "a>0,b>0", "S"),
 ("Log[b]/Log[a] Log[a]/Log[b]", "a>1,b>1", "S"), ("Log[x]/Log[2]-2 Log[x]/Log[4]", "x>0", "S"), ("Exp[2 Log[a]-Log[b]]", "a>0,b>0", "S"),
 ("Exp[I Pi a] Exp[-I Pi a]", "a:R", "S"), ("Log[Exp[I x]]", "x>-3,x<3", "S"), ("Sqrt[Exp[x]]", "x:R", "S"), ("Sqrt[Exp[2 x]]", "x:R", "S"),
 ("Log[2 Cosh[x]]-x-Log[1+Exp[-2 x]]", "x:R", "S"), ("Log[(1+Exp[x])/(1+Exp[-x])]-x", "x:R", "S"), ("1-1/(1+Exp[x])", "x:R", "S"),
 ("Log[Tanh[x]]-Log[Sinh[x]]+Log[Cosh[x]]", "x>0", "S"), ("Exp[-Log[1/a]]", "a>0", "S"), ("Log[1/(1-a)]+Log[1-a]", "a>0,a<1", "S"),
 ("Log[a^2]-2 Log[a]", "a>0", "S"), ("Log[a^2]-2 Log[a]", "a<0", "S"),
]
KINEMATICS = [
 ("Cosh[th1-th2]-Cosh[th1] Cosh[th2]+Sinh[th1] Sinh[th2]", "th1:R,th2:R", "S"), ("Cosh[th1] Cosh[th2]-Sinh[th1] Sinh[th2]", "th1:R,th2:R", "S"),
 ("Tanh[th1-th2]-(Tanh[th1]-Tanh[th2])/(1-Tanh[th1] Tanh[th2])", "th1:R,th2:R", "S"), ("Sqrt[2 m^2 (1+Cosh[th])]", "m>0,th>0", "S"),
 ("Sqrt[2 m^2 (Cosh[th]-1)]", "m>0,th>0", "S"), ("Sqrt[1-4 m^2/(4 m^2 Cosh[th/2]^2)]", "m>0,th>0", "S"),
 ("(Sqrt[s]+Sqrt[s-4 m^2])/(Sqrt[s]-Sqrt[s-4 m^2])-(Sqrt[s]+Sqrt[s-4 m^2])^2/(4 m^2)", "s>4,m>0,m<1", "S"),
 ("-(s-4 m^2)(1-Cos[th])/2-(s-4 m^2)(1+Cos[th])/2+s-4 m^2", "s:R,m:R,th:R", "S"),
 ("(-(s-4 m^2)(1-Cos[th])/2)(-(s-4 m^2)(1+Cos[th])/2)-(s-4 m^2)^2 Sin[th]^2/4", "s:R,m:R,th:R", "S"),
 ("Sqrt[m^2 Sinh[th]^2+m^2]", "m>0,th:R", "S"), ("Sqrt[m^2 Cosh[th]^2-m^2]", "m>0,th>0", "S"),
 ("Tanh[Log[(E0+p)/(E0-p)]/2]", "E0>p,p>0,E0>0", "S"), ("Cosh[Log[(E0+p)/(E0-p)]/2]", "E0>p,p>0,E0>0", "S"),
 ("Exp[ArcTanh[b]]", "b>0,b<1", "S"), ("Cosh[ArcTanh[b]]", "b>0,b<1", "S"), ("Sinh[2 ArcTanh[b]]", "b>0,b<1", "S"),
 ("Tanh[ArcTanh[b1]+ArcTanh[b2]]", "b1>0,b1<1,b2>0,b2<1", "S"),
 ("Sqrt[m1^2+m2^2+2 m1 m2 Cosh[th]]^2", "m1>0,m2>0,th:R", "S"),
 ("(s-(m1+m2)^2)(s-(m1-m2)^2)-(s^2+m1^4+m2^4-2 s m1^2-2 s m2^2-2 m1^2 m2^2)", "s:R,m1:R,m2:R", "S"),
 ("1+2 (-(s-4 m^2)(1-c)/2)/(s-4 m^2)", "s>4,m>0,m<1,c>0,c<1", "S"),
 ("(m Cosh[th]+m Sinh[th])(m Cosh[th]-m Sinh[th])", "m>0,th:R", "S"), ("Exp[th]-Cosh[th]-Sinh[th]", "th:R", "S"),
 ("Cosh[(th1-th2)/2]^2-(1+Cosh[th1-th2])/2", "th1:R,th2:R", "S"), ("Cosh[th1+th2]+Cosh[th1-th2]-2 Cosh[th1] Cosh[th2]", "th1:R,th2:R", "S"),
 ("(Cosh[a]-Cosh[b])/(Sinh[a]-Sinh[b])", "a:R,b:R", "S"), ("Sqrt[(E0-p)(E0+p)]", "E0>p,p>0,E0>0", "S"),
 ("Sinh[ArcTanh[b]] Sqrt[1-b^2]", "b>0,b<1", "S"), ("Log[Sqrt[(1+b)/(1-b)]]-ArcTanh[b]", "b>0,b<1", "F"),
]
PROPAGATOR = [
 ("1/((p^2-m1^2)(p^2-m2^2))-(1/(p^2-m1^2)-1/(p^2-m2^2))/(m1^2-m2^2)", "p:R,m1:R,m2:R", "S"),
 ("1/((x+a)(x+b)(x+c))-(1/((b-a)(c-a)(x+a))+1/((a-b)(c-b)(x+b))+1/((a-c)(b-c)(x+c)))", "x:R,a:R,b:R,c:R", "S"),
 ("m1^2/(p^2-m1^2)-p^2/(p^2-m1^2)", "p:R,m1:R", "S"), ("(p^2+m^2)/(p^2 (p^2-m^2))-2/(p^2-m^2)+1/p^2", "p:R,m:R", "S"),
 ("1/(x+I e)-1/(x-I e)+2 I e/(x^2+e^2)", "x:R,e>0", "S"), ("1/(x-I e)+1/(x+I e)-2 x/(x^2+e^2)", "x:R,e>0", "S"),
 ("Im[1/(s-M^2+I M G)]/(M G)-1/((s-M^2)^2+M^2 G^2)", "s:R,M>0,G>0", "S"), ("Re[1/(s-M^2+I M G)]-(s-M^2)/((s-M^2)^2+M^2 G^2)", "s:R,M>0,G>0", "S"),
 ("Abs[1/(s-M^2+I M G)]^2", "s:R,M>0,G>0", "S"), ("x/(x+y)+y/(x+y)", "x>0,y>0", "S"),
 ("1/(x(1-x))-1/x-1/(1-x)", "x:R", "S"), ("1/(x^2 (1-x))-1/x^2-1/x-1/(1-x)", "x:R", "S"),
 ("(m1^2/(p^2-m1^2)-m2^2/(p^2-m2^2))/(m1^2-m2^2)-p^2/((p^2-m1^2)(p^2-m2^2))", "p:R,m1:R,m2:R", "S"),
 ("((s-m^2)^2-m^4)/s-(s-2 m^2)", "s>0,m:R", "S"), ("1/(s-m^2)-1/s-m^2/(s (s-m^2))", "s>0,m:R", "S"),
 ("1/((1-x)(1-x y))-(1/(1-x)-y/(1-x y))/(1-y)", "x:R,y:R", "S"), ("(1/(k^2-m^2)-1/(k^2-M^2))/(M^2-m^2)", "k:R,m>0,M>0", "S"),
 ("1/((k+q)^2-m^2)+1/((k-q)^2-m^2)-((k+q)^2+(k-q)^2-2 m^2)/(((k+q)^2-m^2)((k-q)^2-m^2))", "k:R,q:R,m:R", "S"),
 ("1/(a+b)(1/a+1/b)-1/(a b)", "a>0,b>0", "S"), ("(1/(1-z)-1/(1+z))/(2 z)-1/(1-z^2)", "z>0,z<1", "S"),
 ("(p^2-m^2)/(p^2+m^2)+2 m^2/(p^2+m^2)+0*p", "p:R,m>0", "S"), ("Sqrt[p^2+m^2]/(p^2+m^2)-1/Sqrt[p^2+m^2]", "p:R,m>0", "S"),
]
BESSELLIP = [
 ("BesselJ[1/2,x]-Sqrt[2/(Pi x)] Sin[x]", "x>0", "F"), ("BesselJ[-1/2,x]/BesselJ[1/2,x]", "x>0,x<3", "F"),
 ("BesselJ[3/2,x]-Sqrt[2/(Pi x)](Sin[x]/x-Cos[x])", "x>0", "F"), ("BesselI[1/2,x]-Sqrt[2/(Pi x)] Sinh[x]", "x>0", "F"),
 ("BesselK[1/2,x]-Sqrt[Pi/(2 x)] Exp[-x]", "x>0", "F"), ("BesselK[3/2,x]/BesselK[1/2,x]", "x>0", "F"),
 ("BesselJ[n-1,x]+BesselJ[n+1,x]-2 n BesselJ[n,x]/x", "x>0,n>0", "F"), ("BesselI[n-1,x]-BesselI[n+1,x]-2 n BesselI[n,x]/x", "x>0,n>0", "F"),
 ("BesselK[n+1,x]-BesselK[n-1,x]-2 n BesselK[n,x]/x", "x>0,n>0", "F"), ("BesselJ[1/2,x]^2+BesselJ[-1/2,x]^2", "x>0", "F"),
 ("EllipticK[1/2]-Gamma[1/4]^2/(4 Sqrt[Pi])", "", "F"), ("EllipticK[-1]-Gamma[1/4]^2/(4 Sqrt[2 Pi])", "", "F"),
 ("2 EllipticE[1/2] EllipticK[1/2]-EllipticK[1/2]^2-Pi/2", "", "F"), ("EllipticE[1]+EllipticK[0]-EllipticE[0]", "", "F"),
 ("Erf[x]+Erfc[x]", "x:R", "F"), ("Erf[I x]/I-Erfi[x]", "x:R", "F"), ("LambertW[x Exp[x]]", "x>0", "F"),
 ("Exp[LambertW[x]]-x/LambertW[x]", "x>0", "F"), ("Log[LambertW[x]]+LambertW[x]-Log[x]", "x>0", "F"),
 ("BesselJ[0,0]+BesselJ[1,0]", "", "F"), ("SphericalBesselJ[0,x]-Sin[x]/x", "x>0", "F"),
]
IDENT = [
 ("(a+b+c)^3-a^3-b^3-c^3-3 (a+b)(b+c)(c+a)", "", "S"), ("(a^2+b^2)(c^2+d^2)-(a c-b d)^2-(a d+b c)^2", "", "S"),
 ("Sin[a]+Sin[b]+Sin[Pi-a-b]-4 Cos[a/2] Cos[b/2] Sin[(a+b)/2]", "a:R,b:R", "S"),
 ("Tan[a]+Tan[b]+Tan[Pi-a-b]-Tan[a] Tan[b] Tan[Pi-a-b]", "a:R,b:R", "S"), ("8 Cos[Pi/7] Cos[2 Pi/7] Cos[3 Pi/7]", "", "F"),
 ("Sin[Pi/5] Sin[2 Pi/5]", "", "F"), ("Sin[Pi/7] Sin[2 Pi/7] Sin[3 Pi/7]", "", "F"), ("Cos[Pi/5]-Cos[2 Pi/5]", "", "F"),
 ("ArcTan[1/2]+ArcTan[1/3]", "", "F"), ("ArcTan[1/2]+ArcTan[1/5]+ArcTan[1/8]", "", "F"), ("Sqrt[2+Sqrt[2+Sqrt[2]]]-2 Cos[Pi/16]", "", "F"),
 ("Fibonacci[n+1] Fibonacci[n-1]-Fibonacci[n]^2-(-1)^n", "n:P", "F"), ("Exp[I Pi/3]-1/2-I Sqrt[3]/2", "", "S"), ("((1+I)/Sqrt[2])^8", "", "S"),
 ("Cosh[Log[2+Sqrt[3]]]", "", "F"), ("Log[2+Sqrt[3]]+Log[2-Sqrt[3]]", "", "F"), ("Cos[ArcSin[x]]^2+x^2", "x>-1,x<1", "S"),
 ("Sin[2 ArcTan[x]]-2 x/(1+x^2)", "x:R", "S"), ("Cos[2 ArcTan[x]]-(1-x^2)/(1+x^2)", "x:R", "S"), ("Tan[ArcSin[x]]-x/Sqrt[1-x^2]", "x>0,x<1", "S"),
 ("ArcSin[x]+ArcCos[x]-Pi/2", "x>-1,x<1", "S"), ("ArcTan[x]+ArcTan[1/x]", "x>0", "S"), ("ArcTan[(1-x)/(1+x)]+ArcTan[x]-Pi/4", "x>0,x<1", "S"),
 ("(x^2-1)^2+4 x^2-(x^2+1)^2", "", "S"), ("(Sin[x]+Cos[x])^2+(Sin[x]-Cos[x])^2", "x:R", "S"),
 ("Sinh[x]^2-Cosh[x]^2+1", "x:R", "S"), ("Cos[x]^2+Sin[x]^2+Cosh[y]^2-Sinh[y]^2-2", "x:R,y:R", "S"),
]
S_ONSHELL = "lambda R: (lambda m, s: {'p': s*m, 'm': m})(mp.mpf(R.uniform(0.5,2)), R.choice([1,-1]))"
S_EM = "lambda R: (lambda m, p: {'E0': mp.sqrt(m*m+p*p), 'p': p, 'm': m})(mp.mpf(R.uniform(0.5,2)), mp.mpf(R.uniform(0.1,3)))"
S_MAND = "lambda R: (lambda m, s, t: {'m': m, 's': s, 't': t, 'u': 4*m*m-s-t})(mp.mpf(R.uniform(0.5,2)), mp.mpf(R.uniform(5,9)), mp.mpf(R.uniform(-3,0)))"
S_MASSLESS = "lambda R: (lambda s, t: {'s': s, 't': t, 'u': -s-t})(mp.mpf(R.uniform(1,5)), mp.mpf(R.uniform(-4,0)))"
S_HYP = "lambda R: (lambda x: {'ch': mp.cosh(x), 'sh': mp.sinh(x)})(mp.mpf(R.uniform(-2,2)))"
S_SPH = "lambda R: (lambda a, b: {'x': mp.sin(a)*mp.cos(b), 'y': mp.sin(a)*mp.sin(b), 'z': mp.cos(a)})(mp.mpf(R.uniform(0,3)), mp.mpf(R.uniform(0,6)))"
S_CS = "lambda R: (lambda a: {'c': mp.cos(a), 's': mp.sin(a)})(mp.mpf(R.uniform(0,6)))"
S_CUBROOT1 = "lambda R: {'z': mp.expjpi(R.choice([2,-2])/mp.mpf(3))}"
S_SQ2 = "lambda R: {'r': R.choice([1,-1])*mp.sqrt(2)}"
S_CBRT2 = "lambda R: {'t': mp.cbrt(2)*mp.expjpi(R.choice([0,2,-2])/mp.mpf(3))}"
S_QUAD = "lambda R: {'b': (3+R.choice([1,-1])*mp.sqrt(5))/2}"
S_LOR = "lambda R: (lambda g: {'g': g, 'b': mp.sqrt(1-1/g**2)})(mp.mpf(R.uniform(1.2,4)))"
S_EIK = "lambda R: (lambda m, pk: {'pp': m*m, 'mm': m*m, 'pk': pk, 'kk': 0})(mp.mpf(R.uniform(0.5,2)), mp.mpf(R.uniform(0.3,3)))"
S_THR = "lambda R: (lambda m1, m2: {'s': (m1+m2)**2, 'm1': m1, 'm2': m2})(mp.mpf(R.uniform(0.5,2)), mp.mpf(R.uniform(0.5,2)))"
MODULO = [
 ("(p^2+m^2)/(2 m^2)", "p^2==m^2", S_ONSHELL), ("(p^2+m^2)^2-4 m^2 p^2", "p^2==m^2", S_ONSHELL),
 ("(E0^2-p^2)/m^2", "E0^2==p^2+m^2", S_EM), ("E0^4-p^4-m^2 (E0^2+p^2)", "E0^2==p^2+m^2", S_EM), ("Sqrt[E0^2-p^2]", "E0^2==p^2+m^2", S_EM),
 ("(E0+p)(E0-p)/m^2", "E0^2==p^2+m^2", S_EM), ("s t+t u+u s", "s+t+u==4 m^2", S_MAND), ("u^2-(4 m^2-s-t)^2+1", "s+t+u==4 m^2", S_MAND),
 ("s^2+t^2+u^2+2 (s t+t u+u s)", "s+t+u==0", S_MASSLESS), ("s^3+t^3+u^3-3 s t u", "s+t+u==0", S_MASSLESS),
 ("ch^4-sh^4", "ch^2-sh^2==1", S_HYP), ("ch^2 sh^2+sh^4", "ch^2-sh^2==1", S_HYP),
 ("x^4+y^4+z^4+2 x^2 y^2+2 y^2 z^2+2 x^2 z^2", "x^2+y^2+z^2==1", S_SPH), ("c^3 s+c s^3", "c^2+s^2==1", S_CS), ("(1-c^2)/s^2", "c^2+s^2==1", S_CS),
 ("z^4+z^2", "z^2+z+1==0", S_CUBROOT1), ("z^2+1/z^2", "z^2+z+1==0", S_CUBROOT1), ("r^4+r^2", "r^2==2", S_SQ2), ("1/(r+1)", "r^2==2", S_SQ2),
 ("1/(t^2+t+1)", "t^3==2", S_CBRT2), ("b^3", "b^2==3 b-1", S_QUAD), ("g^2 b^2", "g^2 (1-b^2)==1", S_LOR),
 ("1/(pp+2 pk-mm)", "pp==mm && kk==0", S_EIK), ("(s-m1^2-m2^2)^2-4 m1^2 m2^2", "s==(m1+m2)^2", S_THR),
]
