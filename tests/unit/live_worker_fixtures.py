import os
import time


def blocked(*,canvas):
    canvas.text('phase','native-call stand-in');canvas.flush(force=True)
    time.sleep(20)
    return 1


def broken(*,canvas):raise ValueError('intentional worker failure')
def crash(*,canvas):os._exit(17)
def oversized(*,canvas):return 'x'*10000

def precision(*,canvas):
    canvas.number('mp',value='1/3',minimum='0',maximum='2',digits=30,policy='observation')
    for i in range(100):
        values=canvas.checkpoint(at=i)
        canvas.metric('value',values['mp']);canvas.flush()
        time.sleep(.01)
    return values['mp']


def slow_scan(*, canvas):
    from wolfsymb.live.jobs import parameter_scan
    canvas.number('scale', value=1., minimum=0., maximum=10., policy='algorithm')
    def value(point, controls):
        time.sleep(.02)
        return point*controls['scale']
    return parameter_scan(value, list(range(40)), canvas=canvas)


def oversized_partial(*, canvas):
    from wolfsymb.live.controls import Stopped
    error = Stopped()
    error.partial = 'x'*10000
    raise error


def observed_solver(kind, delay=0, *, canvas):
    import wolfsymb as w
    from wolfsymb.live.jobs import IterationObserver
    from wolfsymb.numerics.roots import find_root
    from wolfsymb.numerics.optimize import find_minimum
    from wolfsymb.numerics.quadrature import nintegrate
    x=w.symbol('workerObserverX')
    listener=IterationObserver(canvas)
    if delay:canvas.interval=0
    def observer(event):
        if delay:time.sleep(delay)
        listener(event)
    if kind=='root':
        result=find_root(x*x-2,x,1,method='newton',observer=observer)
        return dict(root=result.root.real,converged=result.converged,events=listener.snapshot())
    if kind=='minimum':
        result=find_minimum((x-1)**4+x*x,[x],[3],observer=observer)
        return dict(value=result.value.real,point=[v.real for v in result.point],events=listener.snapshot())
    result=nintegrate(x*x,(x,0,.25,.5,.75,1),method='gauss-kronrod',observer=observer)
    return dict(value=result.value.real,converged=result.converged,events=listener.snapshot())
