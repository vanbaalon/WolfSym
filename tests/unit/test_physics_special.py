"""Stage 4 exact identities, independent sums, derivatives, branches and surfaces."""
from fractions import Fraction
import pytest
import mpmath as mp
import wolfsymb as w
from wolfsymb.mathematica_bridge import Session
from wolfsymb.errors import UnsupportedDomainError

x,z,q=w.symbols('x z q');r=w.rational

def close(expr,ref,digits=50):
    b=w.evaluate(expr,backend='arb',digits=digits)
    assert b.certified
    with mp.workdps(digits+80):
        actual=mp.mpc(b.real,b.imag);expected=ref()
        assert abs(actual-expected)<mp.mpf(10)**(-digits+2)*max(1,abs(expected))
    return b

@pytest.mark.parametrize('n',[0,1,5,64,1000])
@pytest.mark.parametrize('order',[-3,0,1,2,3])
def test_finite_harmonic_sums(n,order):
    expected=sum((Fraction(k)**(-order) for k in range(1,n+1)),Fraction())
    assert w.harmonic_number(n,order)==w.number(expected)

def test_exact_values_and_expansion():
    assert w.harmonic_number(5)==r(137,60)
    assert w.barnes_g(5)==12
    assert w.barnes_g(-3)==0
    assert w.function_expand(w.hurwitz_zeta(2,3))==w.pi**2/6-r(5,4)
    assert w.expand(w.harmonic_number(x,-1)-x*(x+1)/2)==0
    assert w.expand(w.hurwitz_zeta(-1,x)+(x*x-x+r(1,6))/2)==0

@pytest.mark.parametrize('digits',[50,80])
def test_certified_complex_values(digits):
    close(w.harmonic_number(r(1,3)+w.I/7),lambda:mp.harmonic(mp.mpf(1)/3+mp.j/7),digits)
    close(w.harmonic_number(r(2,3),1+r(1,10**40)),lambda:mp.zeta(1+mp.mpf(10)**-40)-mp.zeta(1+mp.mpf(10)**-40,mp.mpf(5)/3),digits)
    close(w.hurwitz_zeta(r(3,2)+w.I/9,r(2,3)+w.I/5),lambda:mp.zeta(mp.mpf(3)/2+mp.j/9,mp.mpf(2)/3+mp.j/5),digits)
    close(w.barnes_g(r(-2,3)+w.I/5),lambda:mp.barnesg(-mp.mpf(2)/3+mp.j/5),digits)

@pytest.mark.parametrize('index',[1,2,3,4])
@pytest.mark.parametrize('nome',[r(1,5),-r(1,5),r(1,5)+w.I/7,r(99,100)])
def test_theta_conventions(index,nome):
    def ref():
        b=w.evaluate(nome,backend='arb',digits=80)
        return mp.jtheta(index,mp.mpf(1)/3,mp.mpc(b.real,b.imag))
    close(w.elliptic_theta(index,r(1,3),nome),ref)

@pytest.mark.parametrize('index',[1,2,3,4])
def test_theta_derivatives_period_and_heat_equation(index):
    theta=w.elliptic_theta(index,z,r(1,5))
    close(w.substitute(w.diff(theta,z,2),{z:r(1,3)}),lambda:mp.jtheta(index,mp.mpf(1)/3,mp.mpf(1)/5,2))
    sign=-1 if index<3 else 1
    residual=w.elliptic_theta(index,r(1,3)+w.pi,r(1,5))-sign*w.elliptic_theta(index,r(1,3),r(1,5))
    close(residual,lambda:mp.mpf(0))
    f=w.elliptic_theta(index,z,q)
    assert w.expand(4*q*w.diff(f,q)+w.diff(f,z,2))==0

def test_recurrences_and_barnes_derivative():
    a=r(2,3)+w.I/7
    close(w.barnes_g(a+1)-w.gamma(a)*w.barnes_g(a),lambda:mp.mpf(0))
    close(w.harmonic_number(a+1,2)-w.harmonic_number(a,2)-1/(a+1)**2,lambda:mp.mpf(0))
    close(w.hurwitz_zeta(r(3,2),a+1)-w.hurwitz_zeta(r(3,2),a)+a**(-r(3,2)),lambda:mp.mpf(0))
    close(w.substitute(w.diff(w.barnes_g(z),z),{z:a}),lambda:mp.diff(mp.barnesg,mp.mpf(2)/3+mp.j/7))

def test_series_and_laurent():
    h=w.series(w.harmonic_number(x),x,0,3)
    assert w.expand(h.normal()-(x*w.zeta(2)-x*x*w.zeta(3)+x**3*w.zeta(4)))==0
    h=w.series(w.hurwitz_zeta(1+x,3),x,0,2)
    assert h.coefficient(-1)==1
    assert h.coefficient(0)==-w.polygamma(0,3)
    assert h.coefficient(1)==-w.stieltjes_gamma(1,3)
    t=w.series(w.elliptic_theta(2,z,x),x,0,3)
    assert w.expand(t.normal()-2*x**r(1,4)*w.cos(z)-2*x**r(9,4)*w.cos(3*z))==0
    assert w.expand(w.series(w.barnes_g(1+x),x,0,1).coefficient(1)-(w.log(2*w.pi)-1)/2)==0

@pytest.mark.parametrize('n',range(7))
def test_polynomials_and_whittaker(n):
    v=r(2,7)
    close(w.chebyshev_t(n,v),lambda:mp.chebyt(n,mp.mpf(2)/7))
    close(w.chebyshev_u(n,v),lambda:mp.chebyu(n,mp.mpf(2)/7))
    close(w.gegenbauer_c(n,r(3,4),v),lambda:mp.gegenbauer(n,mp.mpf(3)/4,mp.mpf(2)/7))
    close(w.whittaker_w(r(1,3),r(2,5),r(3,2)+w.I/4),lambda:mp.whitw(mp.mpf(1)/3,mp.mpf(2)/5,mp.mpf(3)/2+mp.j/4))

def test_domains_and_unsupported_cases():
    for index in (0,5):
        with pytest.raises(UnsupportedDomainError):w.elliptic_theta(index,1,r(1,5))
    with pytest.raises(UnsupportedDomainError):w.evaluate(w.elliptic_theta(3,1,2),backend='arb')
    with pytest.raises(UnsupportedDomainError):w.chebyshev_t(x,z)
    assert w.diff(w.hurwitz_zeta(x,3),x).head.orders
    assert w.domain_info(w.elliptic_theta(3,z,q)).conditions()
    report=w.function_expand(w.hurwitz_zeta(2,x),report=True)
    assert report['required_conditions']

def test_serialization_and_bridge():
    for e in [w.harmonic_number(z,2),w.hurwitz_zeta(2,z),w.barnes_g(z),w.elliptic_theta(2,z,q)]:
        assert w.deserialize(w.serialize(e))==e
        assert w.parse(w.to_text(e))==e
        assert w.from_mathematica(w.to_mathematica(e))==e
    s=Session()
    for code,output in [('HarmonicNumber[5]','137/60'),('BarnesG[5]','12'),('ChebyshevT[3,x]','4*x^3 - 3*x')]:
        reply=s.eval(code);assert reply['ok'],reply
        assert reply['output'].replace(' ','')==output.replace(' ','')

@pytest.mark.parametrize('j',range(1,5))
def test_theta_quasiperiod(j):
    a=r(1,3)+w.I/7;nome=r(1,5)
    # pi*tau = -i Log(q), not Log(q)/(2*pi*i).
    expected=(-1 if j in (1,4) else 1)*w.exp(-2*w.I*a)/nome*w.elliptic_theta(j,a,nome)
    close(w.elliptic_theta(j,a-w.I*w.log(nome),nome)-expected,lambda:mp.mpf(0),80)

def test_zeros_contexts_and_derivative_expansion():
    assert w.series(w.barnes_g(x),x,0,2).coefficient(1)==1
    assert w.series(w.barnes_g(x-1),x,0,2).coefficient(2)==-1
    c=w.context(stage="physics4");a=w.symbol('a',context=c)
    assert w.harmonic_number(a).context==c
    assert w.whittaker_w(1,2,a).context==c
    assert w.chebyshev_t(3,a).context==c
    d=w.diff(w.harmonic_number(z,x),x)
    assert w.function_expand(d)==d
    with pytest.raises(UnsupportedDomainError):w.gegenbauer_c(0,x)
    assert w.expand(w.gegenbauer_c(2,x)-(2*x*x-1))==0

def test_physics_tail_and_shifted_coefficient():
    # 2607.12151, cell 18: coefficient for exp(-t*sigma)*sigma^n*log(sigma).
    for power in (1,2):
        coef=120*((w.harmonic_number(5)-w.EulerGamma-w.log(2)) if power==1 else
                  (w.EulerGamma-w.harmonic_number(5)+w.log(2))**2+w.polygamma(1,6))/64
        close(coef,lambda:mp.quad(lambda s:mp.exp(-2*s)*s**5*mp.log(s)**power,[0,1,mp.inf]),80)
    # 2402.13835, cell 44, gammaExpl[4], M->0: -960*M^2*zeta(5).
    m=w.symbol('M')
    shifted=-48*(2*w.zeta(3)-w.hurwitz_zeta(3,1-w.I*m)-w.hurwitz_zeta(3,1+w.I*m)
                 -w.I*m*(w.hurwitz_zeta(4,1-w.I*m)-w.hurwitz_zeta(4,1+w.I*m)))
    assert w.expand(w.series(shifted,m,0,2).coefficient(2)+960*w.zeta(5))==0
    # 2304.13043 cell 5: the (2*pi) powers cancel in Upsilon_1(z).
    a=r(2,3)+w.I/5
    close(w.barnes_g(a)*w.barnes_g(2-a),lambda:mp.barnesg(mp.mpf(2)/3+mp.j/5)*mp.barnesg(mp.mpf(4)/3-mp.j/5),80)

def test_function_expand_shared_engines_and_conditions():
    gamma=w.function_expand(w.gamma(x+1)/w.gamma(x),report=True)
    assert gamma['value']==x
    assert gamma['required_conditions'] and gamma['identity_conditions']
    psi=w.function_expand(w.polygamma(0,x+1)-w.polygamma(0,x),report=True)
    assert psi['value']==1/x
    assert psi['required_conditions']
    assert w.function_expand(w.hypergeometric2F1(1,1,2,x))==-w.log(1-x)/x
    s=Session()
    assert s.eval('FunctionExpand[HurwitzZeta[2,3]]')['output'].replace(' ','')=='Pi^2/6-5/4'
    assert s.eval('FunctionExpand[HarmonicNumber[z],Assumptions->z>0]')['ok']

@pytest.mark.parametrize('order,shift',[(1,2),(1,3),(2,3),(3,7)])
def test_stieltjes_integer_shift(order,shift):
    close(w.stieltjes_gamma(order,shift),lambda:mp.stieltjes(order,shift),80)
