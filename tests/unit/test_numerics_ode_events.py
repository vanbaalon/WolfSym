"""Within-step event roots: analytic controls, multiplicity and explicit fallbacks."""
from fractions import Fraction as F
import pytest
import wolfsymb as w
from wolfsymb.errors import UnsupportedDomainError

t,u=w.symbols('eventT eventU')

def solve(g,*,digits=50,method='Taylor',direction=0,terminal=False,interval=(0,1),initial=None,detection='auto',**kw):
    return w.solve_ivp(w.ODESystem([1],[u],t),interval,[interval[0] if initial is None else initial],digits=digits,method=method,
        events=[w.ODEEvent(g,terminal,direction,detection=detection)],**kw)

def times(s):return [float(e.time) for e in s.events]

@pytest.mark.parametrize('digits',[30,50,80])
@pytest.mark.parametrize('state',[False,True])
def test_two_roots_inside_one_step(digits,state):
    x=u if state else t;g=(x-F(1,4))*(x-F(3,4))
    s=solve(g,digits=digits)
    assert s.steps==1 and times(s)==[.25,.75] and s.complete
    assert [e.multiplicity for e in s.events]==[1,1]
    assert all(e.polynomial_interval==(F(v),F(v)) for e,v in zip(s.events,[.25,.75]))
    assert not times(solve(g,digits=digits,detection='sign'))

@pytest.mark.parametrize('backward',[False,True])
@pytest.mark.parametrize('direction',[-1,0,1])
def test_direction_odd_multiplicity_and_grazing(backward,direction):
    interval=(1,0) if backward else (0,1)
    s=solve((u-F(1,4))**3*(u-F(3,4)),direction=direction,interval=interval)
    expected=([.75,.25] if backward else [.25,.75]) if direction==0 else ([.25] if backward else [.75]) if direction==1 else ([.75] if backward else [.25])
    assert times(s)==expected
    g=solve((u-F(1,2))**2,direction=direction,interval=interval)
    assert times(g)==([.5] if direction==0 else [])
    if direction==0:assert g.events[0].multiplicity==2

@pytest.mark.parametrize('method',['Exponential','DOP853','Radau','BDF'])
def test_time_polynomial_on_machine_methods(method):
    s=solve((t-F(1,4))*(t-F(3,4)),method=method,digits=15,detection='polynomial')
    assert times(s)==[.25,.75] and all(e.detection=='polynomial-time' for e in s.events)
    assert s.event_detection[0]['sign_steps']==0


def test_terminal_first_in_integration_order_and_domain():
    g=(u-F(1,4))*(u-F(3,4))
    for interval,expected in [((0,1),.25),((1,0),.75)]:
        s=solve(g,terminal=True,interval=interval)
        assert s.reason=='terminal_event' and times(s)==[expected]
        assert float(s.integration_interval[1])==expected
        with pytest.raises(UnsupportedDomainError):s(interval[1])


def test_initial_breakpoint_and_identically_zero_events():
    s=solve(u*(u-F(1,2))*(u-1),breakpoints=[F(1,2)])
    assert times(s)==[0,.5,1] and s.events[0].detection=='initial'
    z=solve(w.number(0));assert times(z)==[0] and z.event_detection[0]['identically_zero_steps']==1
    s=solve(u,terminal=True);assert s.steps==0 and times(s)==[0]


def test_unavailable_auto_diagnostics_and_strict_rejection():
    for g,reason in [(lambda t,y,ctx:y[0]-ctx.mpf(1)/2,'callback'),(w.sin(t-F(1,2)),'nonpolynomial'),((t+1)**65,'powers')]:
        s=solve(g)
        assert s.complete and s.event_detection[0]['sign_steps']>0
        assert any(reason in r for r in s.event_detection[0]['fallback_reasons'])
        with pytest.raises(UnsupportedDomainError):solve(g,detection='polynomial')
    s=solve(u-F(1,2),method='Exponential');assert times(s)==[.5]
    assert s.event_detection[0]['fallback_reasons']==['state polynomial requires Taylor dense output']
    with pytest.raises(UnsupportedDomainError):solve(u,detection='polynomial',method='Exponential')
    with pytest.raises(ValueError):w.ODEEvent(u,detection='sample')


def test_nonlinear_taylor_trajectory_root_refines_without_certification():
    # y=1/(1+t), no finite polynomial lift; y=3/4 at t=1/3.
    errors=[]
    for digits in [30,50]:
        s=w.solve_ivp(w.ODESystem([-u*u],[u],t),(0,1),[1],digits=digits,method='Taylor',events=[w.ODEEvent((u-F(3,4))**2)])
        assert len(s.events)==1 and s.events[0].multiplicity==2 and not s.certified
        ctx=s._c;errors.append(abs(s.events[0].time.to_mpmath(ctx)-ctx.mpf(1)/3))
        assert errors[-1]<ctx.mpf(10)**(-digits+4)
    assert errors[1]<errors[0]


def test_ndsolve_preserves_explicit_detection_and_branch_metadata():
    f=w.function('eventFunction',1)
    eq=[(w.diff(f(t),t),1),(f(F(1,2)),F(1,2))]
    s=w.ndsolve(eq,f(t),(t,0,1),digits=30,method='Taylor',events=[w.ODEEvent((f(t)-F(1,4))*(f(t)-F(3,4)),detection='polynomial')])
    assert times(s)==[.25,.75] and s.event_detection[0]['polynomial_steps']==2
    with pytest.raises(UnsupportedDomainError):w.ndsolve(eq,f(t),(t,0,1),events=[w.ODEEvent(f(t),detection='polynomial')])


def test_high_degree_interval_isolation_multiple_roots_and_boundary_exclusion():
    # Ten simple rational roots in [0,1], nonreal roots, and roots just outside.
    roots=[F(i,11) for i in range(1,11)]
    g=(t*t+1)**4*(t+F(1,10**20))*(t-1-F(1,10**20))
    for r in roots:g*=t-r
    s=solve(g,digits=30,detection='polynomial')
    assert times(s)==pytest.approx([float(r) for r in roots],abs=1e-14)
    for event,root in zip(s.events,roots):
        assert event.polynomial_interval[0]<=root<=event.polynomial_interval[1]
    # Irrational repeated roots inside a non-power expression use low-degree
    # square-free isolation, preserving multiplicity.
    s=solve((t*t-F(1,2))**2*(t+1),detection='polynomial')
    assert len(s.events)==1 and s.events[0].multiplicity==2
    assert times(s)==pytest.approx([2**-.5])


def test_unused_complex_state_does_not_disable_real_event():
    v=w.symbol('eventUnusedComplex')
    s=w.solve_ivp(w.ODESystem([1,w.I*v],[u,v],t),(0,1),[0,1],digits=30,method='Taylor',events=[w.ODEEvent(u-F(1,2),detection='polynomial')])
    assert times(s)==[.5] and s.event_detection[0]['sign_steps']==0


def test_unresolved_high_degree_multiple_root_budget_is_explicit():
    g=(t*t-F(1,2))**2*(t+1)**14
    s=solve(g)
    assert s.event_detection[0]['sign_steps']==1 and not s.events
    assert s.event_detection[0]['fallback_reasons']==['event isolation exceeds 512 subdivisions']
    with pytest.raises(UnsupportedDomainError,match='512 subdivisions'):solve(g,detection='polynomial')
