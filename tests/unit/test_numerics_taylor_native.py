"""Prepared native jets: analytic controls, ownership, dispatch and failure recovery."""
from fractions import Fraction as F
import gc
import pytest
import wolfsymb as w
from wolfsymb.numerics.ode_taylor import TaylorProgram
from wolfsymb.numerics.values import context


def native():
    cls=getattr(w._core,'NFloatTaylorProgram',None)
    if cls is None:pytest.skip('rebuilt native Taylor extension required')
    return cls


def program(rhs,c):
    t,y=w.symbols('ntTime ntState')
    return TaylorProgram(w.ODESystem([rhs(t,y)],[y],t),c)


@pytest.mark.parametrize('digits',[30,50,100,200,1195])
@pytest.mark.parametrize('kind',['square','reciprocal','time','linear'])
def test_coefficients_against_analytic_series(digits,kind):
    native();c=context(digits);ref=context(digits+50)
    rhs={'square':lambda t,y:y*y,'reciprocal':lambda t,y:1/y,
         'time':lambda t,y:t*t,'linear':lambda t,y:-F(2,3)*y}[kind]
    p=program(rhs,c);it=p.coefficient_orders(c.zero,[c.one],[8,20,40])
    first=next(it);frozen=[r[:] for r in first];second=next(it);last=next(it)
    assert first==frozen and first[0]==second[0][:9] and second[0]==last[0][:21]
    assert (p._native is None)==(kind=='linear')
    for k,v in enumerate(last[0]):
        expected=(ref.one if kind=='square' else ref.binomial(ref.mpf(1)/2,k)*2**k if kind=='reciprocal'
                  else (ref.one if k==0 else ref.mpf(1)/3 if k==3 else ref.zero) if kind=='time'
                  else (-ref.mpf(2)/3)**k/ref.factorial(k))
        assert abs(ref.convert(v)-expected)<ref.mpf(10)**(-digits+4)*max(1,abs(expected))
        assert v._mpf_[3]<=c.prec


def test_prepared_plan_independent_steps_contexts_and_lifetime():
    native();c=context(50);p=program(lambda t,y:y*y,c)
    a=p.coefficients(c.zero,[c.one],20);prepared=p._native
    b=p.coefficients(c.one,[c.mpf(2)],20)
    assert p._native is prepared and b[0]==[c.mpf(2)**(k+1) for k in range(21)]
    assert a[0]==[c.one]*21
    jet=prepared.start(c.zero,[c.one],20);del p,prepared;gc.collect()
    assert c.mpf(jet.extend(10)[0][-1])==1
    p=program(lambda t,y:y*y,c);p.coefficients(c.zero,[c.one],20);old=p._native
    c.dps=100;p.coefficients(c.zero,[c.one],20)
    assert p._native is not old and p._native_prec==c.prec


def test_unsupported_heads_complex_and_old_extension(monkeypatch):
    native();c=context(50)
    p=program(lambda t,y:w.sin(t)+y,c);p.coefficients(c.zero,[c.one],20);assert p._native is None
    p=program(lambda t,y:w.I*y,c);p.coefficients(c.zero,[c.one],20);assert p._native is None
    p=program(lambda t,y:y*y,c);got=p.coefficients(c.zero,[c.j],20)
    assert got[0]==[c.j**(k+1) for k in range(21)]
    monkeypatch.delattr(w._core,'NFloatTaylorProgram')
    p=program(lambda t,y:y*y,c);assert p.coefficients(c.zero,[c.one],20)[0]==[c.one]*21
    assert p._native is None


def test_native_cancellation_and_portable_recovery():
    cls=native();c=context(100)
    # y'=A-y with y(0)=A: the zero first derivative is legitimate. The native
    # cancellation guard must reject it, and portable recurrence must retain it.
    A=10**60;p=program(lambda t,y:A-y,c)
    p._prepare_native();assert p._native is None  # Affine automatic dispatch stays portable.
    p._native=cls([(1,[]),(0,[1]),(3,[1]),(2,[0,2])],[3],[c.mpf(A),c.zero,-c.one,c.zero],1,c.prec)
    jet=p._native.start(c.zero,[c.mpf(A)],20)
    with pytest.raises(ValueError,match='cancellation'):jet.extend(20)
    with pytest.raises(ValueError):jet.extend(20)
    got=p.coefficients(c.zero,[c.mpf(A)],20)
    assert got[0]==[c.mpf(A)]+[c.zero]*20
    nonlinear=program(lambda t,y:y*(A-y),c)
    assert nonlinear.coefficients(c.zero,[c.mpf(A)],20)[0]==[c.mpf(A)]+[c.zero]*20
    assert nonlinear._native is not None
    # A small residual after severe cancellation is also recovered.
    got=p.coefficients(c.zero,[c.mpf(A)-1],20)
    for k in range(1,21):assert abs(got[0][k]-(-1)**(k+1)/c.factorial(k))<c.mpf('1e-95')


def test_failure_after_prefix_recomputes_original_state(monkeypatch):
    native();c=context(80);p=program(lambda t,y:y*y,c);p._prepare_native()
    real=p._native
    class FailLate:
        def start(self,*args):
            jet=real.start(*args)
            class Jet:
                def extend(self,n):
                    if n>8:raise ValueError('range limit')
                    return jet.extend(n)
            return Jet()
    p._native=FailLate();it=p.coefficient_orders(c.zero,[c.one],[8,20])
    first=next(it);first[0][0]=123
    assert next(it)[0]==[c.one]*21
    assert first[0][0]==123


def test_native_bounds_validation_and_cancellation():
    cls=native();c=context(60)
    p=cls([(0,[1])],[0],[c.zero],1,c.prec)
    for nodes in ([(4,[0,0])],[(9,[])],[(0,[2])],[(2,[])]):
        with pytest.raises(ValueError):cls(nodes,[0],[c.zero],1,c.prec)
    with pytest.raises(ValueError):p.start(c.zero,[],20)
    with pytest.raises(ValueError):p.start(c.zero,[c.one],513)
    with pytest.raises(ValueError):p.start(c.nan,[c.one],20)
    with pytest.raises(ValueError):p.start(c.zero,[c.ldexp(c.one,2**70)],20)
    jet=p.start(c.zero,[c.one],20)
    with pytest.raises(ValueError):jet.extend(0)
    jet.extend(10)
    with pytest.raises(ValueError):jet.extend(10)
    with pytest.raises(w.errors.OperationAborted):
        with w.abort_scope() as a:
            a.abort();jet.extend(20)
    with pytest.raises(w.errors.TimeBudgetExceeded):
        with w.time_limit(1e-6):
            import time
            time.sleep(.001);p.start(c.zero,[c.one],20)
    large=cls([(0,[1])],[0]*512,[c.zero],512,c.prec)
    with pytest.raises(ValueError):large.start(c.zero,[c.one]*512,512)
    wide=cls([(0,[1])]*4096,[0],[c.zero]*4096,1,c.prec)
    with pytest.raises(ValueError,match='storage limit'):wide.start(c.zero,[c.one],512)


def test_full_nonlinear_dense_trajectory_and_backward_derivative():
    native();t,y=w.symbols('ntT ntY');c=context(120)
    for interval in ((0,F(1,4)),(0,F(-1,4))):
        s=w.solve_ivp(w.ODESystem([y*y],[y],t),interval,[1],digits=80,method='Taylor',
            rtol=F(1,10**72),atol=F(1,10**74))
        assert s.complete
        for k in range(33):
            q=interval[1]*F(k,32);xx=c.mpf(q.numerator)/q.denominator;v=1/(1-xx)
            assert abs(s(q).values[0].to_mpmath(c)-v)<c.mpf('1e-69')
            assert abs(s.derivative(q).values[0].to_mpmath(c)-v*v)<c.mpf('1e-68')


def test_coupled_distinct_rows_and_time_product():
    native();c=context(80);t,y,z=w.symbols('ntT ntY ntZ')
    p=TaylorProgram(w.ODESystem([y*y,y*z],[y,z],t),c)
    assert p.coefficients(c.zero,[c.one,c.mpf(2)],40)==[[c.one]*41,[c.mpf(2)]*41]
    p=program(lambda t,y:t*y,c);rows=p.coefficients(c.zero,[c.one],40)
    for k,v in enumerate(rows[0]):
        expected=c.zero if k%2 else 1/(2**(k//2)*c.factorial(k//2))
        assert abs(v-expected)<c.mpf('1e-78')


def test_singular_reciprocal_preserves_portable_error():
    native();c=context(50);p=program(lambda t,y:1/y,c)
    with pytest.raises(ZeroDivisionError):p.coefficients(c.zero,[c.zero],20)
