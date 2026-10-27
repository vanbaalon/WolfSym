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
