from fractions import Fraction as F
import math
import mpmath as mp
import pytest
import wolfsymb as w
from wolfsymb.hypergeom.rational_system import RationalLinearSystem
from wolfsymb.hypergeom import ContinuationPath, ThetaOperator
from wolfsymb.errors import UnsupportedDomainError, NoCertifiedMethod
x,p=w.symbols('x p')

def close(ball,expected,digits=25):
    c=mp.mp.clone();c.dps=digits+30
    value=c.mpc(ball.to_mpc(digits+30))
    assert abs(value-expected(c))<c.mpf(10)**-digits

def test_ordinary_transport_boundary_and_roundtrip():
    s=RationalLinearSystem.from_scalar([1,0,1],x)
    assert s.gauge==((1,0),(0,1))
    assert all(v==0 for row in s.gauge_residual for v in row)
    v=s.solve([1,0]).evaluate(F(1,3),digits=30)
    close(v[0,0],lambda c:c.cos(c.mpf(1)/3))
    close(v[1,0],lambda c:-c.sin(c.mpf(1)/3))
    t=s.transport([0,F(1,3)],digits=30).matrix
    inv=s.transport([F(1,3),0],digits=30).matrix
    assert (inv@t).contains_identity()
    b=s.boundary_solution([(0,[1,0],0),(1,[1,0],1)],basepoint=0)
    close(b.evaluate(F(1,2),digits=30)[0,0],lambda c:c.sin(c.mpf(1)/2)/c.sin(1))
    assert b.evaluate(0,digits=30)[0,0].contains_zero()
    assert b.evaluate(1,digits=30)[0,0].contains(1)

def test_jordan_logs_and_monodromy():
    s=RationalLinearSystem([[0,1/x],[0,0]],x)
    basis=s.local_basis(0)
    assert basis.series_exact(4)==((1,w.log(x)),(0,1))
    M=s.monodromy(ContinuationPath.circle(centre=0,radius=F(1,4)),basis=basis,digits=30).matrix
    assert M[0,0].contains(1) and M[1,1].contains(1) and M[1,0].contains_zero()
    close(M[0,1],lambda c:2*c.pi*c.j)
    for q in [F(1,5),F(1,3)]:
        phi=basis.evaluate(q,digits=30)
        assert (phi.inv()@phi).contains_identity()
    fractional=RationalLinearSystem([[F(1,3)/x,1/x],[0,F(1,3)/x]],x).local_basis(0)
    assert len(fractional.coefficients_exact(4))==2

def test_integer_resonance_and_scalar_pf():
    s=RationalLinearSystem([[0,1],[0,-1/x]],x)
    assert s.local_basis(0).series_exact(4)==((1,w.log(x)),(0,1/x))
    pf=RationalLinearSystem.from_scalar([-F(1,4),1-2*x,x*(1-x)],x)
    b0,b1=pf.local_basis(0),pf.local_basis(1)
    a=b0.coefficients_exact(8)[0]
    assert [row[0] for row in a]==[F(math.comb(2*k,k)**2,16**k) for k in range(8)]
    t=pf.connection(b0,b1,[0,F(1,2),1],digits=25).matrix
    u=pf.connection(b1,b0,[1,F(1,2),0],digits=25).matrix
    assert (t@u).contains_identity()
    for q in [F(1,5),F(2,5)]:
        close(b0.evaluate(q,digits=30)[0,0],lambda c:c.hyp2f1(c.mpf(1)/2,c.mpf(1)/2,1,c.mpf(q.numerator)/q.denominator))

def test_cyclic_search_and_exceptional_parameters():
    s=RationalLinearSystem([[0,0],[0,0]],x)
    assert s.local_basis(0).series_exact(4)==((1,0),(0,1))
    for value in [0,1]:
        a=RationalLinearSystem([[0,p],[0,0]],x,parameters={p:value})
        assert a.solve([0,1]).evaluate(1,digits=20)[0,0].contains(value)
    with pytest.raises(UnsupportedDomainError):RationalLinearSystem([[1/p]],x,parameters={p:0})
    with pytest.raises(UnsupportedDomainError):RationalLinearSystem([[p]],x)
    with pytest.raises(NoCertifiedMethod):RationalLinearSystem([[1/x**2]],x).local_basis(0)
    for matrix in [[[1/x]],[[1/(x*x-2)]]]:
        a=RationalLinearSystem(matrix,x)
        with pytest.raises(UnsupportedDomainError):a.transport([-2,2])
    a=RationalLinearSystem([[1/x]],x)
    with pytest.raises(UnsupportedDomainError):a.solve([1],0)
    assert a.transport([1,1],digits=20).matrix[0,0].contains(1)

def test_equation_adapter_and_conversion():
    from wolfsymb.calculus import Equation
    from wolfsymb.mathematica_bridge import Session
    f,g=w.function('f',1),w.function('g',1)
    eqs=[Equation(2*w.diff(f(x),x),2*g(x)),Equation(w.diff(g(x),x),-f(x)),Equation(f(0),1),Equation(g(0),0)]
    sol=w.dsolve_linear(eqs,[f(x),g(x)],x)
    close(sol.evaluate(F(1,3))[0,0],lambda c:c.cos(c.mpf(1)/3))
    with pytest.raises(UnsupportedDomainError):w.dsolve_linear([Equation(w.diff(f(x),x),f(x)**2)],[f(x)],x)
    with pytest.raises(UnsupportedDomainError):w.dsolve_linear([Equation(w.diff(f(x),x),1)],[f(x)],x)
    session=Session()
    r=session.handle({'op':'eval','input':"sol10=DSolve[{f'[x]==g[x],g'[x]==-f[x],f[0]==1,g[0]==0},{f[x],g[x]},x]"})
    assert r['ok'],r
    assert 'LinearSystemData' in r['output']
    r=session.handle({'op':'eval','input':'LinearSystemValue[sol10,1/3,20]'})
    assert r['ok'] and 'Interval' in r['output'],r

def test_period4_exact_coefficients_rank_and_offgrid_residual():
    t=w.symbol('theta10')
    op=ThetaOperator.from_polynomial(t**4-x*(t+F(1,5))*(t+F(2,5))*(t+F(3,5))*(t+F(4,5)),t,x)
    s=w.RationalLinearSystem.from_scalar(op.to_d(),x)
    basis=s.local_basis(0,candidates=[0]);cs=basis.coefficients_exact(14)
    assert len(cs)==4
    a=F(1)
    for n,row in enumerate(cs[0]):
        if n:a*=F(math.prod(5*(n-1)+k for k in range(1,5)),625*n**4)
        assert row[0]==a and all(v==0 for v in row[1:])
    # The recurrence checks all logarithmic channels, independently cross-check native balls.
    native=basis.scalar_basis.coefficients(14,50)
    for e in range(4):
        for n in range(14):
            for k in range(4):assert native[e][n][k].contains(cs[e][n][k])
    for q in (F(1,7),F(2,7)):
        phi=basis.evaluate(q,digits=40)
        assert (phi.inv()@phi).contains_identity()
        close(phi[0,0],lambda c:c.hyper([c.mpf(k)/5 for k in range(1,5)],[1,1,1],c.mpf(q.numerator)/q.denominator),35)
        # Independent symmetric finite difference of the full certified matrix.
        h=F(1,10**14);plus=basis.evaluate(q+h,digits=65);minus=basis.evaluate(q-h,digits=65)
        c=mp.mp.clone();c.dps=70
        for i in range(4):
            for j in range(4):
                derivative=(c.mpc(plus[i,j].to_mpc(70))-c.mpc(minus[i,j].to_mpc(70)))/(c.mpf(2)/10**14)
                rhs=sum(w.approx(w.substitute(s.matrix[i][k],{x:q}),digits=70).to_mpmath(c)*c.mpc(phi[k,j].to_mpc(70)) for k in range(4))
                assert abs(derivative-rhs)/(1+abs(rhs))<c.mpf('1e-23')

def test_input_contracts_paths_and_boundary_conditioning():
    from wolfsymb.errors import NumericalPrecisionError
    with pytest.raises(UnsupportedDomainError):RationalLinearSystem([[0.1]],x)
    s=RationalLinearSystem.from_scalar([1,0,1],x)
    with pytest.raises(ValueError):s.transport([0,1],digits=True)
    with pytest.raises(ValueError):s.solve([1])
    with pytest.raises(ValueError):s.solve([1,0]).evaluate(1,path=[1,2])
    with pytest.raises(ValueError):s.solve([1,0]).evaluate(1,path=[0,2])
    with pytest.raises(ValueError):s.monodromy([0,1])
    ill=s.boundary_solution([(0,[1,0],1),(0,[1,F(1,10**60)],1+F(1,10**60))],basepoint=0)
    result=ill.evaluate(F(1,3),digits=35)
    close(result[0,0],lambda c:c.cos(c.mpf(1)/3)+c.sin(c.mpf(1)/3),30)
    assert float(result.info['condition_estimate'])>1e59
    singular=s.boundary_solution([(0,[1,0],1),(0,[1,0],2)],basepoint=0)
    with pytest.raises((NumericalPrecisionError,ValueError,ZeroDivisionError)):singular.evaluate(1)
    f,g=w.function('f',1),w.function('g',1)
    with pytest.raises(Exception):w.dsolve_linear([(p*w.diff(f(x),x),f(x))],[f(x)],x,parameters={p:0})
    with pytest.raises(UnsupportedDomainError):w.dsolve_linear([(w.diff(f(x),x),f(x)*g(x)),(w.diff(g(x),x),f(x))],[f(x),g(x)],x)
    with pytest.raises(ValueError):s.local_basis(0).coefficients_exact(1)
