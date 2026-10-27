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
