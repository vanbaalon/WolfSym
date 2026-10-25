"""Stage 1 primitive gallery. Run with --output /path/to/gallery."""
from pathlib import Path
import argparse
import struct
import zlib
from wolfsymb import viz, symbol, sin


def raster_tile():
    """Small deterministic PNG fixture, created without optional imaging packages."""
    width,height=80,48
    pixels=b''.join(b'\0'+b''.join(bytes((40+int(130*x/width),70+int(120*y/height),180)) for x in range(width)) for y in range(height))
    def chunk(kind,data):
        return struct.pack('>I',len(data))+kind+data+struct.pack('>I',zlib.crc32(kind+data)&0xffffffff)
    return b'\x89PNG\r\n\x1a\n'+chunk(b'IHDR',struct.pack('>IIBBBBB',width,height,8,2,0,0,0))+chunk(b'IDAT',zlib.compress(pixels))+chunk(b'IEND',b'')


def primitive_gallery():
    blue='#3067c9';teal='#168574';amber='#be7e23';ink='#172236'
    nodes=[]
    def card(name,position,children):
        nodes.append(viz.group([
            viz.rectangle((0,0),(5.65,2.35),fill='#f7f9fc',stroke='#dce4ef',width=1),
            viz.text(name,(.25,2.05),math=False,anchor='start',font_size=16,stroke=ink),
            *children],transform=viz.translate(*position),name=name))
    card('01  Points, lines and arrows',(.2,5.4),[
        viz.line([(.4,.55),(1.25,1.4),(2.1,.65),(2.8,1.35)],stroke=blue,width=2.5),
        *[viz.point(p,stroke=blue,size=5) for p in [(.4,.55),(1.25,1.4),(2.1,.65),(2.8,1.35)]],
        viz.arrow((3.3,.55),(5,1.4),stroke=teal,width=3,head_size=13),
        viz.text(r'\vec{v}',(4.45,1.5),stroke=teal,font_size=20)])
    card('02  Circles, ellipses and disks',(6.15,5.4),[
        viz.circle((1.1,1.05),.65,stroke=blue,width=2.3),
        viz.ellipse((2.9,1.05),(.9,.45),stroke=teal,fill='#dcefe9',width=2),
        viz.disk((4.7,1.05),.5,stroke=amber,fill='#efc985',width=2)])
    card('03  Polygons, groups and transforms',(.2,2.85),[
        viz.polygon([(.45,.45),(1.4,1.65),(2.3,.45)],fill='#dce8fc',stroke=blue,width=2),
        viz.group([viz.rectangle((-.5,-.5),(.5,.5),fill='#dcefe9',stroke=teal,width=2)],
                  transform=viz.translate(3.1,1.05) @ viz.rotate(.4)),
        viz.group([viz.rectangle((-.5,-.5),(.5,.5),stroke=amber,width=2,dash=(5,4))],
                  transform=viz.translate(4.65,1.05) @ viz.Transform((1,.2,.35,1,0,0)))])
    card('04  Bézier paths and local clipping',(6.15,2.85),[
        viz.bezier([(.35,.5),(.8,1.8),(1.9,-.1),(2.45,1.35)],stroke=blue,width=2.5),
        viz.group([viz.circle((4.1,1),.9,fill='#dcefe9',stroke=teal,width=2),
                   viz.line([(3,.4),(5.3,1.7)],stroke=amber,width=3)],clip=(3.35,.5,4.95,1.5)),
        viz.rectangle((3.35,.5),(4.95,1.5),stroke='#92a3b8',dash=(4,4),width=1)])
    card('05  Vector mathematics and safe text',(.2,.3),[
        viz.text(r'\int_0^\infty e^{-x^2}\,dx=\frac{\sqrt{\pi}}{2}',(2.8,1.25),font_size=24,stroke=blue),
        viz.text('LaTeX glyphs stay vector in SVG and PDF',(.4,.45),math=False,anchor='start',font_size=13,stroke='#62758b')])
    card('06  Embedded raster and pixel sizes',(6.15,.3),[
        viz.image(raster_tile(),(.45,.45),(2.55,1.65),name='Embedded PNG',metadata={'fixture':'80x48 RGB'}),
        viz.text(r'\mathrm{PNG}\;80\times48',(4,1.4),font_size=19),
        viz.text('Raster layer recorded in export manifest',(2.9,.75),math=False,anchor='start',font_size=11)])
    nodes.append(viz.text('PANEL COORDINATES',(.98,.025),coordinates='panel',anchor='end',math=False,font_size=10,stroke='#62758b',id='panel-label'))
    nodes.append(viz.text('12 px offset',(28,22),coordinates='pixel',offset=(12,0),anchor='start',math=False,font_size=10,stroke='#62758b',id='pixel-label'))
    return viz.graphics(nodes,x=(0,12),y=(0,8),width=1100,height=850,axes=False,
                        title=r'\text{WolfViz: 2D graphics primitives}',clip_to_view=False)


def gallery(output):
    output=Path(output);output.mkdir(parents=True,exist_ok=True)
    figure=primitive_gallery()
    for suffix in ('html','svg','json'):
        figure.save(output/f'primitives.{suffix}')
    x=symbol('x')
    annotation=viz.plot(sin(x),x=(-6,6),title=r'\sin x').with_primitives(
        viz.point((0,0),id='origin',name='Marked zero',stroke='#b94d31',size=5,metadata={'meaning':'user annotation'}),
        viz.annotation(r'\sin(0)=0',(0,0),position=(2,.85),id='zero-callout',stroke='#b94d31',width=2))
    annotation.save(output/'annotated-curve.html');annotation.save(output/'annotated-curve.svg')
    return figure


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',default='primitive-gallery')
    args=parser.parse_args()
    gallery(args.output)
    print(f'Primitive gallery saved in {Path(args.output).resolve()}')
