"""Stage 2: portable overlays, linked panels, insets and shared guides."""
from pathlib import Path
import argparse
from wolfsymb import viz, symbols, sin, cos, exp


def figures():
    x,a=symbols('x a'); control={a:viz.slider(.25,3,value=1)}
    sine=viz.explore(sin(a*x),x=(-6,6),parameters=control,title=r'\sin(ax)',width=1000,height=600)
    cosine=viz.explore(cos(a*x),x=(-4,4),parameters=control,title=r'\cos(ax)',width=1000,height=600)
    combined=viz.overlay(sine,cosine,title=r'\sin(ax),\;\cos(ax)')
    linked=viz.grid([sine,cosine],sharex=True,sharey=True,names=['Sine','Cosine'],title=r'\text{Linked views}',width=1200)
    detail=viz.explore(sin(a*x),x=(-.8,.8),parameters=control,title=r'\text{Detail}')
    annotated=sine.with_primitives(viz.point((0,0),size=5,stroke='#b94d31'),viz.annotation(r'\sin(0)=0',(0,0),position=(2,.7),stroke='#b94d31'))
    zoomed=viz.inset(annotated,detail,bounds=(.57,.5,.4,.47),legend='none')
    colors=('#3067c9','#f7f9fc','#b94d31')
    def rgb(color):return tuple(int(color[i:i+2],16) for i in (1,3,5))
    tiles=[]
    for i in range(32):
        t=i/31; segment=min(1,int(t*2)); f=t*2-segment
        color='#'+''.join(f'{round(u+(v-u)*f):02x}' for u,v in zip(rgb(colors[segment]),rgb(colors[segment+1])))
        tiles.append(viz.rectangle((i/32,0),((i+1)/32,1),fill=color,stroke=color,width=0))
    scalar=viz.graphics([*tiles,viz.text(r'u\in[-1,1]',(.5,.5),coordinates='panel',placement='fixed',font_size=25,stroke='#172236')],x=(0,1),y=(0,1),aspect='auto',axes=False,title=r'\text{Declared scalar colors}',width=1000,height=600)
    decay=viz.explore(exp(-x*x)*cos(a*x),x=(-4,4),parameters=control,title=r'e^{-x^2}\cos(ax)')
    mixed=viz.grid([[combined,zoomed],[scalar,decay]],names=['Overlay','Inset','Scalar colors','Damped curve'],width=1500,height=1150,title=r'\text{Composition: one portable document}',colorbars=[viz.colorbar(-1,1,label='u',colors=colors,panels=['panel:2'])])
    independent=viz.grid([sine,cosine],shared_parameters=False,names=['Independent sine','Independent cosine'])
    panel_legends=viz.grid([combined,decay],legend='panel',names=['Overlay','Damped curve'])
    return {'linked':linked,'overlay':combined,'inset':zoomed,'composition':mixed,'independent':independent,'panel-legends':panel_legends}


def gallery(output):
    output=Path(output);output.mkdir(parents=True,exist_ok=True)
    result=figures()
    for name,figure in result.items():
        for suffix in ('html','svg','json'):
            figure.save(output/f'{name}.{suffix}')
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',default='composition-gallery')
    args=parser.parse_args();gallery(args.output)
    print(f'Composition gallery saved in {Path(args.output).resolve()}')
