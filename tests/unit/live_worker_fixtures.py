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
