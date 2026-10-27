"""Mixed physics-style cases (dimensionless ratios, kinematics, propagator algebra), reduced analogues authored
for this corpus. Same entry format as corpus_a.py."""
PHYSICS = [
 # dimensionless ratios and units-style algebra
 ("(m v^2/2)/(m c^2) - v^2/(2 c^2)","m>0,v>0,c>0"), ("Sqrt[1-v^2/c^2]^2","v>0,c>0,v<c"), ("1/Sqrt[1-v^2/c^2]^2","v>0,c>0,v<c"),
 ("(1/Sqrt[1-b^2]-1)(1/Sqrt[1-b^2]+1)","b>0,b<1"), ("(1/Sqrt[1-b^2])^2(1-b^2)","b>0,b<1"), ("b/Sqrt[1-b^2]/(1/Sqrt[1-b^2])","b>0,b<1"),
 ("(1+b)/(1-b)-(1+b)^2/(1-b^2)","b>0,b<1"), ("Sqrt[(1+b)/(1-b)] Sqrt[(1-b)/(1+b)]","b>0,b<1"), ("Sqrt[(1+b)/(1-b)]-(1+b)/Sqrt[1-b^2]","b>0,b<1"),
 ("(g^2-1)/g^2","g>1"), ("Sqrt[g^2-1]/g","g>1"), ("Sqrt[1-1/g^2]","g>1"), ("g Sqrt[1-1/g^2]-Sqrt[g^2-1]","g>1"),
 ("(a G m/r)^2/(G m/r)^2","a>0,G>0,m>0,r>0"), ("G m M/r^2 r^2/(G m M)","G>0,m>0,M>0,r>0"), ("Sqrt[G M/r^3]^2 r^3","G>0,M>0,r>0"),
 ("(2 Pi Sqrt[r^3/(G M)])^2/(4 Pi^2)","G>0,M>0,r>0"), ("Sqrt[2 G M/r]^2 r/(2 G M)","G>0,M>0,r>0"), ("(1-2 G M/(r c^2))/(1-2 G M/(r c^2))","G>0,M>0,r>0,c>0"),
 # kinematics
 ("v0 t+a t^2/2-(v0+a t/2) t","t>0,a:R,v0:R"), ("(v0+a t)^2-v0^2-2 a (v0 t+a t^2/2)","t>0,a:R,v0:R"), ("Sqrt[v0^2+2 a d]^2-v0^2","a>0,d>0,v0>0"),
 ("(Sqrt[v0^2+2 a d]-v0)/a-2 d/(Sqrt[v0^2+2 a d]+v0)","a>0,d>0,v0>0"), ("v^2 Sin[2 th]/g-2 v^2 Sin[th] Cos[th]/g","v>0,g>0,th>0,th<1"),
 ("(v Sin[th])^2/(2 g)-v^2 (1-Cos[th]^2)/(2 g)","v>0,g>0,th:R"), ("Tan[th] x-g x^2/(2 v^2 Cos[th]^2)-x (Sin[th]/Cos[th])+g x^2 (1+Tan[th]^2)/(2 v^2)-g x^2/(2 v^2)-g x^2 Tan[th]^2/(2 v^2)","v>0,g>0,x>0,th>0,th<1"),
 ("m1 v1+m2 v2-(m1+m2) (m1 v1+m2 v2)/(m1+m2)","m1>0,m2>0"), ("((m1-m2)/(m1+m2))^2+4 m1 m2/(m1+m2)^2","m1>0,m2>0"), ("(2 m1/(m1+m2))^2 m2/m1+((m1-m2)/(m1+m2))^2-1","m1>0,m2>0"),
 # relativistic kinematics
 ("Sqrt[p^2+m^2]^2-p^2-m^2","p>0,m>0"), ("(Sqrt[p^2+m^2]-p)(Sqrt[p^2+m^2]+p)","p>0,m>0"), ("1/(Sqrt[p^2+m^2]-p)-(Sqrt[p^2+m^2]+p)/m^2","p>0,m>0"),
 ("(Sqrt[p^2+m^2]+p)/(Sqrt[p^2+m^2]-p)-(Sqrt[p^2+m^2]+p)^2/m^2","p>0,m>0"), ("Log[(Sqrt[p^2+m^2]+p)/m]-ArcSinh[p/m]","p>0,m>0"),
 ("ArcTanh[p/Sqrt[p^2+m^2]]-ArcSinh[p/m]","p>0,m>0"), ("Cosh[ArcSinh[p/m]]-Sqrt[p^2+m^2]/m","p>0,m>0"), ("Tanh[ArcSinh[p/m]]-p/Sqrt[p^2+m^2]","p>0,m>0"),
 ("Sqrt[s]^2","s>0"), ("(s-4 m^2)/s","s>4 m^2,m>0"), ("Sqrt[1-4 m^2/s]^2 s","s>4,m>0,m<1"), ("Sqrt[(s-(m1+m2)^2)(s-(m1-m2)^2)]^2","s>9,m1>0,m1<1,m2>0,m2<1"),
 ("(s+t+u-4 m^2)","s:R,t:R,u:R,m>0"), ("s t+t u+u s-(s+t+u)^2/2+(s^2+t^2+u^2)/2","s:R,t:R,u:R"), ("(s-t)^2-(s+t)^2+4 s t","s:R,t:R"),
 # propagator algebra
 ("1/(p^2-m^2)-1/(p^2-m^2)(1+m^2/p^2)+m^2/(p^2 (p^2-m^2))","p>0,m>0"), ("1/(k^2-m^2)-1/(k^2)","k>2,m>0,m<1"), ("1/(k^2 (k^2-m^2))-1/(m^2 (k^2-m^2))+1/(m^2 k^2)","k>2,m>0,m<1"),
 ("1/((k+p)^2-m^2)-1/((k+p)^2-m^2)","k:R,p:R,m>0"), ("(k^2+m^2)/(k^2+m^2)^2","k:R,m>0"), ("1/(k^2+m^2)^2 (k^2+m^2)","k:R,m>0"),
 ("(1/(k^2+a^2)-1/(k^2+b^2))/(b^2-a^2)-1/((k^2+a^2)(k^2+b^2))","k:R,a>0,b>0,a<b"), ("1/((x-a)(x-b))-(1/(x-a)-1/(x-b))/(a-b)","x:R,a:R,b:R,a<b"),
 ("1/(1-x)+1/(1+x)-2/(1-x^2)","x>0,x<1"), ("(1-x)^(-1)-x/(1-x)-1","x>0,x<1"), ("p^2/(p^2+m^2)-1+m^2/(p^2+m^2)","p:R,m>0"), ("(p^2-m^2)/(p^2+m^2)+2 m^2/(p^2+m^2)","p:R,m>0"),
 ("Sqrt[m^2+p^2]/Sqrt[m^2+p^2]^3","m>0,p>0"), ("(m^2+p^2)^(-1/2)(m^2+p^2)","m>0,p>0"), ("(m^2+p^2)^(3/2)/(m^2+p^2)","m>0,p>0"),
 ("Exp[-I en t] Exp[I en t]","en:R,t:R"), ("Exp[-I (en t-p x)] Exp[I (en t-p x)]","en:R,t:R,p:R,x:R"), ("Abs[Exp[-I en t]]^2","en:R,t:R"), ("Cos[w t]^2+Sin[w t]^2","w:R,t:R"),
 ("A Cos[w t]+B Sin[w t]-Sqrt[A^2+B^2] Cos[w t-ArcTan[B/A]]","A>0,B>0,w:R,t:R"), ("(1/2 m w^2 A^2 Cos[w t]^2+1/2 m w^2 A^2 Sin[w t]^2)","m>0,w>0,A>0,t:R"),
 ("Sqrt[1+Tan[th]^2]-1/Cos[th]","th>0,th<1"), ("Sin[th]/Sqrt[1-Sin[th]^2]","th>0,th<1"), ("Cos[th]/Sqrt[1-Cos[th]^2]","th>0,th<1"),
 ("(Sin[th1] Cos[th2]-Cos[th1] Sin[th2])^2+(Cos[th1] Cos[th2]+Sin[th1] Sin[th2])^2","th1:R,th2:R"),
 ("Sqrt[(1-Cos[th])/(1+Cos[th])]-Tan[th/2]","th>0,th<3"), ("(1-Cos[th])/Sin[th]^2-1/(1+Cos[th])","th>0,th<3"), ("Cos[th]^2/(1-Sin[th])-1-Sin[th]","th>0,th<1"),
 ("Sinh[x]/Cosh[x]-Tanh[x]","x:R"), ("(Cosh[x]-1)/Sinh[x]-Tanh[x/2]","x>0"), ("1/Cosh[x]^2+Tanh[x]^2","x:R"),
 ("Sqrt[1-x^2]^2+x^2","x>-1,x<1"), ("Sqrt[1+x^2]^2-x^2","x:R"), ("Sqrt[a^2+b^2]^2-a^2-b^2","a:R,b:R"), ("Sqrt[(a+b)^2]","a>0,b>0"), ("Sqrt[(a-b)^2]","a>b"),
 ("Sqrt[a^2 b^2]-a b","a>0,b>0"), ("Sqrt[x^2+2 x+1]","x>0"), ("Sqrt[x^2-2 x+1]","x>1"), ("Sqrt[4 x^2]","x>0"), ("Sqrt[x^2/4]","x<0"),
]
