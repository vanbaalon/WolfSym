"""Small authored worker functions for live-output demonstrations and validation."""
import time


def driven_oscillator(steps=1000,delay=.005,*,canvas):
    """Fixed-step Verlet; drive changes only future forces, never prior history."""
    if type(steps) is not int or not 1<=steps<=100000 or not 0<=delay<=.1:raise ValueError('invalid demo workload')
    canvas.slider('drive',value=0.,minimum=-1.,maximum=1.,step=.01,policy='driven',label='Drive force')
    canvas.number('report_every',value=1,minimum=1,maximum=10,step=1,policy='observation',label='Report every N steps')
    canvas.select('diagnostic',value='position',options=['position','energy'],policy='observation',label='Diagnostic')
    canvas.button('mark',label='Mark current state')
    trace=canvas.series('position',max_points=1000)
    canvas.text('method','Velocity Verlet; drive changes future forcing at checkpoints')
    x,v=1.,0.;dt=.01;marks=[]
    for i in range(steps):
        controls=canvas.checkpoint(at=i)
        for _ in range(controls.pressed('mark')):marks.append([i,x,v])
        force=controls['drive']
        v+=.5*dt*(force-x);x+=dt*v;v+=.5*dt*(force-x)
        if i%int(controls['report_every'])==0 or i==steps-1:
            trace.append((i+1)*dt,x);canvas.metric('step',i+1)
            canvas.metric('diagnostic',x if controls['diagnostic']=='position' else .5*(x*x+v*v))
            canvas.progress((i+1)/steps);canvas.flush()
        if delay:time.sleep(delay)
    return {'t':steps*dt,'x':x,'v':v,'steps':steps,'marks':marks}


def adaptive_oscillator(end=100., max_step=.01, *, canvas):
    """Static harmonic IVP, retaining the adaptive state through pause/resume."""
    from ..numerics.steppers import ODEStepper
    from .jobs import run_ode
    canvas.text('method', 'DOP853 harmonic oscillator; controls act between accepted steps')
    stepper = ODEStepper(lambda t, y: [y[1], -y[0]], (0., end), [1., 0.],
                         max_step=max_step)
    return run_ode(stepper, canvas=canvas)


def oscillator_scan(points=None, *, canvas):
    """Each frequency is a fresh IVP; duration edits affect the next point only."""
    from ..numerics.steppers import ODEStepper
    from .jobs import parameter_scan
    if points is None:points = [i/20 for i in range(1, 101)]
    canvas.number('duration', value=10., minimum=1., maximum=100.,
                  policy='algorithm', label='Duration for the next frequency')
    def observable(frequency, controls):
        solver = ODEStepper(lambda t, y: [y[1], -frequency*frequency*y[0]],
                            (0., controls['duration']), [1., 0.])
        while solver.status == 'running':solver.step()
        if solver.status != 'completed':raise RuntimeError(solver.message)
        return solver.state.y[0]
    return parameter_scan(observable, points, canvas=canvas)


def observed_calculation(kind='root', digits=15, *, canvas):
    """Small static problems using the N3b iteration observer contract."""
    from .. import api
    from ..numerics.roots import find_root
    from ..numerics.optimize import find_minimum
    from ..numerics.quadrature import nintegrate
    from .jobs import IterationObserver
    if kind not in ('root','minimum','quadrature'):
        raise ValueError('kind must be root, minimum or quadrature')
    x,y=api.symbol('liveObserverX'),api.symbol('liveObserverY')
    observer=IterationObserver(canvas)
    if kind=='root':
        result=find_root(api.cos(x)-x,x,initial=1,method='newton',digits=digits,observer=observer)
        return dict(status='converged' if result.converged else 'not-converged',
                    point=[result.root.real],reason=result.reason,diagnostics=observer.snapshot())
    if kind=='minimum':
        result=find_minimum((1-x)**2+100*(y-x*x)**2,[x,y],[-1,1],digits=digits,observer=observer)
        return dict(status='converged' if result.converged else 'not-converged',
                    point=[v.real for v in result.point],value=result.value.real,
                    reason=result.reason,diagnostics=observer.snapshot())
    result=nintegrate(api.exp(-x*x),(x,*[i/8 for i in range(33)]),digits=digits,
                      method='gauss-kronrod',observer=observer)
    return dict(status='converged' if result.converged else 'not-converged',
                value=result.value.real if result.value is not None else None,
                reason=result.reason,diagnostics=observer.snapshot())
