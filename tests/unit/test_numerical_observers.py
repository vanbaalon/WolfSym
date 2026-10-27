import dataclasses
import json
import math
import time

import pytest
import wolfsymb as w
from wolfsymb.errors import UnsupportedDomainError
from wolfsymb.numerics.functions import NumericFunction
from wolfsymb.numerics.roots import find_root
from wolfsymb.numerics.optimize import find_minimum
from wolfsymb.numerics.quadrature import nintegrate
from wolfsymb.numerics.observers import IterationEvent
from wolfsymb.live.jobs import IterationObserver
from wolfsymb.live.controls import ControlState, Stopped
from wolfsymb import live

x,y=w.symbols('observerX observerY')


def canonical(result):
    return repr(result)


@pytest.mark.parametrize('digits',[15,50])
def test_root_observer_preserves_portable_result_and_precision(digits):
    fn=NumericFunction(lambda t,ctx:ctx.cos(t)-t,precision='arbitrary')
    kwargs=dict(initial=.5,method='newton',digits=digits)
    ordinary=find_root(fn,**kwargs)
    events=[];observed=find_root(fn,observer=events.append,**kwargs)
    assert canonical(ordinary)==canonical(observed)
    assert events[0].phase=='initial' and events[-1].phase=='finished'
    assert all(isinstance(s,IterationEvent) for s in events)
    assert [e.iteration for e in events]==sorted(e.iteration for e in events)
    if digits==50:assert len(events[-1].point[0])>=49
    with pytest.raises(dataclasses.FrozenInstanceError):events[-1].iteration=0
    with pytest.raises(TypeError):events[-1].point[0]='bad'
    assert observed.converged


def test_root_observer_supported_routes_and_failed_convergence():
    for kw in [dict(initial=1),dict(bracket=(0,2),method='newton'),dict(initial=1,method='halley')]:
        with pytest.raises(UnsupportedDomainError):find_root(x*x-2,x,observer=lambda e:None,**kw)
    events=[]
    r=find_root(x*x-2,x,1,method='newton',max_iterations=1,observer=events.append)
    assert not r.converged and events[-1].reason==r.reason
    assert float(events[-1].point[0])==float(r.root)


@pytest.mark.parametrize('digits',[15,40])
def test_minimum_observer_does_not_add_objective_evaluations(digits):
    # Nonquadratic path exercises SLSQP or projected damped Newton.
    f=(x-1)**4+x*x
    ordinary=find_minimum(f,[x],[3],digits=digits)
    events=[];observed=find_minimum(f,[x],[3],digits=digits,observer=events.append)
    assert canonical(ordinary)==canonical(observed)
    assert events[0].phase=='initial' and events[-1].phase=='finished'
    assert events[-1].evaluations==observed.evaluations
    assert abs(float(events[-1].estimate[0])-float(observed.value))<1e-14
    assert any(e.phase==('major_iteration' if digits==15 else 'accepted') for e in events)


def test_quadratic_and_constrained_minimum_observers():
    events=[]
    direct=find_minimum((x-2)**2,[x],[0],observer=events.append)
    assert direct.method=='quadratic-cholesky' and [e.phase for e in events]==['initial','finished']
    events=[]
    r=find_minimum((x-2)**2+(y-1)**2,[x,y],[0,0],constraints=[w.eq(x+y,1)],observer=events.append)
    base=find_minimum((x-2)**2+(y-1)**2,[x,y],[0,0],constraints=[w.eq(x+y,1)])
    assert canonical(r)==canonical(base)
    assert events[-1].phase=='finished'


@pytest.mark.parametrize('points',[(0,.25,.5,1),(1,.5,.25,0)])
def test_quadrature_segment_prefix_and_unchanged_return(points):
    fn=NumericFunction(lambda t:t*t)
    events=[]
    ordinary=nintegrate(fn,(x,*points),method='gauss-kronrod')
    observed=nintegrate(fn,(x,*points),method='gauss-kronrod',observer=events.append)
    assert ordinary==observed
    segments=[e for e in events if e.phase=='segment']
    assert len(segments)==3
    for event,b in zip(segments,points[1:]):
        assert tuple(map(float,event.computed_interval))==(points[0],b)
        assert abs(complex(event.estimate[0])-(b**3-points[0]**3)/3)<1e-14
        assert float(event.error_estimate)>=0
    assert events[-1].phase=='finished' and events[-1].reason==observed.reason
    for kw in [dict(method='auto'),dict(method='arb'),dict(method='gauss-kronrod',digits=40)]:
        with pytest.raises(UnsupportedDomainError):nintegrate(x,(x,0,1),observer=lambda e:None,**kw)
    with pytest.raises(UnsupportedDomainError):nintegrate(fn,(x,0,'inf'),method='gauss-kronrod',observer=lambda e:None)


def test_observer_exceptions_propagate_without_success():
    def fail(event):
        if event.phase != 'initial':raise ValueError('observer failed')
    with pytest.raises(ValueError,match='observer failed'):find_root(x*x-2,x,1,method='newton',observer=fail)
    with pytest.raises(ValueError,match='observer failed'):find_minimum((x-1)**4,[x],[3],observer=fail)
    with pytest.raises(ValueError,match='observer failed'):nintegrate(x,(x,0,1),method='gauss-kronrod',observer=fail)
    with pytest.raises(TypeError):find_root(x,x,1,method='newton',observer=1)


class Canvas(live.LiveCanvas):
    def __init__(self,stop_at=None):
        super().__init__(interval=1000)
        self.controls={};self.calls=0;self.stop_at=stop_at
    def checkpoint(self,*,at=None):
        self.calls+=1
        if self.calls==self.stop_at:raise Stopped()
        return ControlState({},0,(),{})


def test_partial_quadrature_and_bounded_diagnostic_trace():
    c=Canvas(stop_at=3);observer=IterationObserver(c)
    with pytest.raises(Stopped) as stopped:
        nintegrate(x*x,(x,0,.25,.5,1),method='gauss-kronrod',observer=observer)
    partial=stopped.value.partial
    assert partial['kind']=='iteration-diagnostics' and partial['status']=='cancelled'
    assert tuple(map(float,partial['last']['computed_interval']))==(0.,.5)
    assert abs(complex(partial['last']['estimate'][0])-1/24)<1e-15
    c=Canvas();observer=IterationObserver(c,trace_points=8,max_bytes=4096)
    for i in range(10000):observer(IterationEvent('root','accepted',i,i,50,('1.'+'1'*50,),('1e-40',)))
    s=observer.snapshot()
    assert s['trace_truncated'] and len(s['trace'])<=8 and observer._bytes<=4096
    s['last']['phase']='mutated'
    assert observer.snapshot()['last']['phase']=='accepted'
    with pytest.raises(ValueError):observer(IterationEvent('root','initial',0,0,15))
    c.controls={'drive':{'policy':'driven'}}
    with pytest.raises(ValueError):IterationObserver(c)


def until(run,predicate,timeout=7):
    deadline=time.monotonic()+timeout
    while time.monotonic()<deadline:
        s=run.snapshot()
        if predicate(s):return s
        if s['state'] in ('failed','completed','cancelled'):raise AssertionError(s)
        time.sleep(.005)
    raise AssertionError(run.snapshot())


@pytest.mark.parametrize('kind',['root','minimum','quadrature'])
def test_real_worker_pause_resume_and_stop(kind):
    with live.LiveSession(stop_grace=2) as session:
        r=session.start('tests.unit.live_worker_fixtures:observed_solver',kind=kind)
        r.pause();s=until(r,lambda s:s['state']=='paused')
        time.sleep(.03);assert r.snapshot()['canvas']==s['canvas']
        r.resume();resumed=r.result(8)
        session.release(r)
        r=session.start('tests.unit.live_worker_fixtures:observed_solver',kind=kind)
        assert r.result(8)==resumed
        session.release(r)
        r=session.start('tests.unit.live_worker_fixtures:observed_solver',kind=kind)
        r.pause();until(r,lambda s:s['state']=='paused')
        r.stop();assert r.wait(5)['state']=='cancelled'
        partial=r.partial_result()
        assert partial['kind']=='iteration-diagnostics' and partial['last']['solver']==kind
        assert partial['last']['phase']=='initial'
        with pytest.raises(RuntimeError):r.result()
        r.close();assert r._process.poll() is not None


def test_quadrature_budget_failure_does_not_notify_full_domain():
    events=[]
    result=nintegrate(x*x,(x,0,.5,1),method='gauss-kronrod',max_evaluations=25,observer=events.append)
    assert not result.converged and result.reason=='evaluation_limit'
    assert events[-1].phase=='segment'
    assert tuple(map(float,events[-1].computed_interval))==(0.,.5)


@pytest.mark.parametrize('kind',['root','minimum','quadrature'])
def test_shipped_examples(kind):
    from wolfsymb.live.examples import observed_calculation
    result=observed_calculation(kind,canvas=Canvas())
    assert result['status']=='converged'
    assert result['diagnostics']['last']['phase']=='finished'


def test_unsupported_maximum_and_multistart_observers():
    from wolfsymb.numerics.optimize import find_maximum,multistart_minimum
    with pytest.raises(UnsupportedDomainError):find_maximum(-x*x,[x],[0],observer=lambda e:None)
    with pytest.raises(UnsupportedDomainError):multistart_minimum(x*x,[x],bounds=[(-1,1)],starts=2,seed=1,observer=lambda e:None)


@pytest.mark.parametrize('kind',['root','minimum','quadrature'])
def test_real_mid_iteration_stop_retains_completed_work(kind):
    with live.LiveSession(stop_grace=2) as session:
        r=session.start('tests.unit.live_worker_fixtures:observed_solver',kind=kind,delay=.04)
        until(r,lambda s:s['canvas']['slots'].get('iteration',{}).get('value',0)>=1)
        r.pause();s=until(r,lambda s:s['state']=='paused')
        assert s['canvas']['slots']['iteration']['value']>=1
        time.sleep(.03);assert r.snapshot()['canvas']==s['canvas']
        r.stop();assert r.wait(5)['state']=='cancelled'
        partial=r.partial_result()['last']
        assert partial['iteration']>=1 and partial['phase'] not in ('initial','finished')
        if kind=='quadrature':assert 0<float(partial['computed_interval'][1])<1
