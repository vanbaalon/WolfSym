"""Runnable eight-workflow acceptance campaign; selected source reductions and labeled analogues.

Run from the repository with its installed native extension. No notebook execution.
Source evidence and reproduction boundaries are in physics_stage10_workflows.json.
"""
from fractions import Fraction as F
from pathlib import Path
import math,json,time,resource,platform
import mpmath as mp
import wolfsymb as w
from physics_stage10 import period_system
from physics_stage8_curvature import problem as curvature_problem
from wolfsymb.hypergeom import ContinuationPath
HERE=Path(__file__).resolve().parent
c=mp.mp.clone();c.dps=80

def tail():
    rows=[]
    for n,t,power in [(5,2,1),(5,2,2),(3,3,1)]:
        H=w.harmonic_number(n)-w.EulerGamma-w.log(t)
        expr=F(math.factorial(n),t**(n+1))*(H if power==1 else H**2+w.polygamma(1,n+1))
        value=w.approx(expr,digits=60).to_mpmath(c)
        ref=c.quad(lambda z:c.exp(-t*z)*z**n*c.log(z)**power,[0,1,c.inf])
        err=abs(value-ref);assert err<c.mpf('1e-55')
        rows.append(dict(n=n,t=t,log_power=power,exact=str(expr),independent_quadrature_error=str(err)))
    return dict(digits=60,samples=rows)

def ibp():
    # Authored coefficient system, not a FIRE reduction or a source integral family.
    p=w.symbol('p');A=[[1,p,0,1],[0,p,1,1],[1,2*p,1,2],[2,3*p,1,3]]
    expected=[1,2,3,4];b=w.matrix_dot(A,expected)
    nr=w.null_space(A,report=True);ns=nr["value"];rank=w.matrix_rank(A,report=True)["value"]
    assert rank==2 and len(ns)==2
    assert all(v==0 for row in w.matrix_dot(A,w.matrix_transpose(ns)) for v in row)
    reduced=w.row_reduce([row+[rhs] for row,rhs in zip(A,b)],report=True)["value"]
    # Solve a particular vector from RREF, then restore both free directions.
    particular=[reduced[0][-1],reduced[1][-1],w.number(0),w.number(0)]
    residual=[w.cancel(a-z) for a,z in zip(w.matrix_dot(A,particular),b)]
    assert residual==[0]*4
    reconstruction=[w.cancel(particular[i]+3*ns[0][i]+4*ns[1][i]) for i in range(4)]
    assert reconstruction==expected
    zero=[[w.substitute(v,{p:0}) if isinstance(v,w.Expr) else v for v in row] for row in A]
    assert w.matrix_rank(zero)==2
    return dict(digits='exact',rank=rank,nullity=len(ns),residual=list(map(str,residual)),row_reduction=str(reduced),particular=list(map(str,particular)),reconstruction=list(map(str,reconstruction)),conditions=str(nr.get('conditions')),exceptional_parameter_zero_rank=w.matrix_rank(zero))

def spectrum():
    n=6;Q=[[int(i==j)-int(j==(i+1)%n) for j in range(n)] for i in range(n)]
    A=[[F(5,4)*v for v in row] for row in w.matrix_dot(w.matrix_transpose(Q),Q)]
    expected=[0,F(5,4),F(5,4),F(15,4),F(15,4),5]
    assert w.matrix_rank(A)==5
    r=w.eigensystem(A,digits=50,hermitian=True)
    actual=sorted(v.to_mpmath(c).real for v in r.values)
    error=max(abs(a-c.mpf(e.numerator)/e.denominator) for a,e in zip(actual,map(F,expected)))
    assert r.complete and error<c.mpf('1e-45')
    assert max(map(float,r.residuals))<1e-40
    return dict(digits=50,exact_spectrum=list(map(str,expected)),spectrum_error=str(error),residuals=list(map(str,r.residuals)),clusters=str(r.clusters))

def rg():
    t,u,v=w.symbols('t u v');system=w.ODESystem([u*u,u*v],[u,v],t);rows=[];values=[]
    for d in (30,50):
        sol=w.solve_ivp(system,(0,F(3,4)),[1,2],digits=d,atol=F(1,10**(d-10)),rtol=F(1,10**(d-10)),events=[w.ODEEvent(u-2,True,1)])
        assert sol.complete and len(sol.events)==1
        ev=sol.events[0];err=abs(ev.time.to_mpmath(c)-c.mpf(1)/2)
        assert err<c.mpf(10)**(-d+12)
        vals=[a.to_mpmath(c) for a in sol(F(1,4)).values];values.append(vals)
        assert max(abs(vals[0]-c.mpf(4)/3),abs(vals[1]-c.mpf(8)/3))<c.mpf(10)**(-d+12)
        q=sol._c.mpf(1)/5;ys=sol._values(q);dy=sol._values(q,1);rhs=system.values(q,ys,sol._c,d)
        res=max(abs(a-b) for a,b in zip(dy,rhs));assert res<sol._c.mpf(10)**(-d+15)
        rows.append(dict(digits=d,event_error=str(err),offgrid_residual=str(res),steps=sol.steps))
    return dict(model='authored coupled beta flow u\'=u^2, v\'=uv; u(0)=1,v(0)=2; stop u=2',refinement=rows,precision_difference=str(max(abs(a-b) for a,b in zip(*values))),original_source_status='blocked: source stop predicate already true initially; original full trajectory not replayed')

def boundary():
    def factory(p,ctx):return w.ODESystem(lambda t,y,ctx:[y[1],-p[0]*y[0],y[0]**2],dimension=3,precision='arbitrary')
    def initial(p,ctx):return [0,p[1],0]
    def residual(a,b,p,ctx):return [b[0],b[2]-1]
    r=w.shooting_solve(factory,initial,residual,(0,1),[9,4],residual_tolerance=1e-9)
    assert r.converged
    error=abs(float(r.parameters.values[0])-math.pi**2);assert error<1e-7
    assert abs(float(r(1).values[2])-1)<1e-8
    return dict(digits=15,model='authored Dirichlet y\'\'+lambda*y=0 on [0,1], integral y^2=1; independent eigenvalue pi^2',eigenvalue_error=error,boundary_residual=r.boundary_residual,normalization_residual=abs(float(r(1).values[2])-1),amplification=r.flow_amplification)

def curvature():
    rows=[];t=w.symbol('t');vals=[]
    for n,d in [(16,30),(32,30),(64,30),(100,30),(100,50)]:
        f,base,coef=curvature_problem(2,n,d);upper=96;goal=20 if d==30 else 35
        r=w.nintegrate(f,(t,0,1,2,4,8,16,32,64,upper),digits=d,atol=F(1,10**goal),rtol=F(1,10**goal),max_evaluations=1000000,max_subdivisions=10000)
        assert r.converged
        value=r.value.to_mpmath(c)+base.to_mpmath(c);vals.append(value)
        tail_bound=sum(abs(c.mpf(v)) for v in coef.values())*c.exp(-upper)/(upper*(1-c.exp(-upper)))
        rows.append(dict(cutoff=n,digits=d,value=str(value),quadrature_error=r.quadrature_error,finite_integral_tail_bound=str(tail_bound),series_truncation_error=None))
    changes=[abs(vals[i+1]-vals[i]) for i in range(3)]
    assert changes[2]<changes[1]<changes[0] and changes[2]<c.mpf('1e-7')
    assert abs(vals[-1]-vals[-2])<c.mpf('1e-25')
    assert abs(vals[-1]-c.mpf('0.15985327162487504247'))<c.mpf('1e-18')
    return dict(refinement=rows,cutoff_changes=list(map(str,changes)),precision_difference=str(abs(vals[-1]-vals[-2])),certified=False,scope='g=2 selected source observable; quadrature and finite-tail bounds do not certify the infinite series truncation')

def vacuum():
    g,L=w.symbols('g L');f=(3-6*g*L*L)**2+(F(1,2)-g*L)**2
    allowed=w.reduce_real(w.and_(w.gt(g,0),w.le(g,1)),g)
    r=w.find_minimum(f,[g,L],[F(2,5),F(6,5)],bounds=[(F(1,10),1),(F(1,10),3)],tol='1e-8')
    assert r.converged and float(r.value)<1e-18 and allowed.contains(F(1,2))
    assert abs(float(r.point[0])-.5)<1e-7 and abs(float(r.point[1])-1)<1e-7
    assert float(r.stability.scaled_violation)<1e-9
    return dict(digits=15,point=list(map(str,r.point)),residual_objective=str(r.value),stationarity=r.stability.stationarity,feasibility=r.stability.scaled_violation,classification=r.stability.classification,scope='selected two-channel residual fit, not physical-potential stability or a global minimum claim')

def periods():
    s=period_system();b=s.local_basis(0,candidates=[0]);coeff=b.coefficients_exact(16)
    a=F(1)
    for n,row in enumerate(coeff[0]):
        if n:a*=F(math.prod(5*(n-1)+k for k in range(1,5)),625*n**4)
        assert row[0]==a
    p=F(1,5);phi=b.evaluate(p,digits=40);assert (phi.inv()@phi).contains_identity()
    # Connect a singular basis to an ordinary Taylor basis, then invert.
    ordinary=s.local_basis(F(1,2));T=s.connection(b,ordinary,[0,F(1,4),F(1,2)],digits=35).matrix
    U=s.connection(ordinary,b,[F(1,2),F(1,4),0],digits=35).matrix
    assert (T@U).contains_identity()
    M=s.monodromy(ContinuationPath.circle(centre=0,radius=F(1,4)),basis=b,digits=35).matrix
    error=c.zero
    for i in range(4):
        for j in range(4):
            expected=(2*c.pi*c.j)**(j-i)/math.factorial(j-i) if j>=i else 0
            error=max(error,abs(c.mpc(M[i,j].to_mpc(80))-expected))
    assert error<c.mpf('1e-33')
    # Independently differentiated hypergeometric analytic period at off-grid points.
    offgrid=[]
    for q in [F(1,7),F(2,7)]:
        z=c.mpf(q.numerator)/q.denominator
        f=lambda z:c.hyper([c.mpf(k)/5 for k in range(1,5)],[1,1,1],z)
        jet=[c.diff(f,z,k) for k in range(5)]
        scalar_res=sum(w.approx(sum((v*w.number(q)**j for j,v in enumerate(poly)),w.number(0)),digits=70).to_mpmath(c)*jet[k] for k,poly in enumerate(s.scalar.p))
        offgrid.append(str(abs(scalar_res)));assert abs(scalar_res)<c.mpf('1e-60')
    return dict(digits=35,rank=4,terms=16,connection_inverse=True,known_monodromy_error=str(error),offgrid_scalar_residuals=offgrid,source='CY3_periods.nb cells 8,10,26,28,30; first exponent family, z=3125*x')

def run():
    rows=[]
    for name,fn in [('tail',tail),('ibp-analogue',ibp),('magnon-analogue',spectrum),('rg-event-analogue',rg),('boundary-analogue',boundary),('curvature',curvature),('vacuum-slice',vacuum),('resonant-period',periods)]:
        start=time.perf_counter();evidence=fn();row=dict(name=name,seconds=time.perf_counter()-start,process_peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,status='passed',evidence=evidence);rows.append(row)
        print(name,row['seconds'],'passed',flush=True)
        (HERE/'physics_stage10_campaign_results.json').write_text(json.dumps(dict(environment=platform.platform(),methodology='One fresh acceptance execution per workflow including preparation; cumulative macOS process peak RSS, not per-case memory; no timing speedup claim.',rows=rows),indent=2,default=str)+'\n')
    return rows
if __name__=='__main__':run()
