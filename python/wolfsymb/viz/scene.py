"""Immutable, bounded 2D graphics scenes. No callbacks or executable markup."""
from __future__ import annotations

import base64
from dataclasses import dataclass, fields
import json
import math
from pathlib import Path
import re
import struct

from .spec import canonical, _text

KINDS = {'point', 'line', 'arrow', 'polygon', 'rectangle', 'circle', 'ellipse',
         'disk', 'path', 'text', 'image', 'group'}
FRAMES = {'inherit', 'data', 'panel', 'pixel'}
LIMIT = 1e6


def _number(v, limit=LIMIT):
    if type(v) not in (float, int) or not math.isfinite(v) or abs(v) > limit:
        raise ValueError('scene numbers must be finite and within supported bounds')
    return v


def _pair(v):
    if not isinstance(v, (list, tuple)) or len(v) != 2:
        raise ValueError('expected a 2D coordinate pair')
    return [_number(x,1e100) for x in v]


def _box(v):
    if not isinstance(v, (list, tuple)) or len(v) != 4:
        raise ValueError('expected (xmin, ymin, xmax, ymax)')
    values = [_number(x,1e100) for x in v]
    if values[0] >= values[2] or values[1] >= values[3]:
        raise ValueError('rectangle bounds must be strictly increasing')
    return values


@dataclass(frozen=True)
class Style:
    """Partial style; unspecified properties inherit from the containing group."""
    stroke: str | None = None
    fill: str | None = None
    width: float | None = None
    opacity: float | None = None
    dash: tuple | None = None
    linecap: str | None = None
    linejoin: str | None = None
    size: float | None = None
    font_size: float | None = None

    def __post_init__(self):
        if self.dash is not None:
            object.__setattr__(self, 'dash', tuple(self.dash))
        validate_style(self.to_dict())

    def to_dict(self):
        return {f.name: list(v) if f.name == 'dash' else v
                for f in fields(self) if (v := getattr(self, f.name)) is not None}


def style(**kwargs):
    if 'dash' in kwargs:
        kwargs['dash'] = tuple(kwargs['dash'])
    return Style(**kwargs)


def validate_style(value):
    if not isinstance(value, dict) or set(value) - {f.name for f in fields(Style)}:
        raise ValueError('invalid scene style')
    for k, v in value.items():
        if k in ('stroke', 'fill'):
            if not isinstance(v, str) or not re.fullmatch(r'(?:#[0-9a-fA-F]{3}|#[0-9a-fA-F]{4}|#[0-9a-fA-F]{6}|#[0-9a-fA-F]{8}|[a-zA-Z]{1,24})', v):
                raise ValueError('colors must be named colors or hexadecimal colors')
        elif k == 'dash':
            if not isinstance(v, list) or not 1 <= len(v) <= 16:
                raise ValueError('dash must have 1–16 lengths')
            for x in v:
                _number(x, 100)
                if x < 0:
                    raise ValueError('negative dash length')
            if not any(v):
                raise ValueError('dash must contain a positive length')
        elif k in ('linecap', 'linejoin'):
            if v not in ({'butt', 'round', 'square'} if k == 'linecap' else {'round', 'miter', 'bevel'}):
                raise ValueError('invalid line cap/join')
        else:
            _number(v, 160 if k == 'font_size' else 100)
            if v < 0 or (k in ('size', 'font_size') and v == 0) or (k == 'opacity' and v > 1):
                raise ValueError('invalid style magnitude')


@dataclass(frozen=True)
class Transform:
    """SVG-style affine matrix (a,b,c,d,e,f); A @ B applies B first."""
    matrix: tuple = (1, 0, 0, 1, 0, 0)

    def __post_init__(self):
        object.__setattr__(self, 'matrix', tuple(self.matrix))
        if len(self.matrix) != 6:
            raise ValueError('affine transform needs six coefficients')
        for x in self.matrix:
            _number(x)

    def __matmul__(self, other):
        a,b,c,d,e,f = self.matrix
        g,h,i,j,k,l = other.matrix
        return Transform((a*g+c*h,b*g+d*h,a*i+c*j,b*i+d*j,a*k+c*l+e,b*k+d*l+f))


def translate(x, y):
    return Transform((1,0,0,1,x,y))


def scale(x, y=None):
    return Transform((x,0,0,x if y is None else y,0,0))


def rotate(angle):
    """Rotation in radians, counterclockwise in data/panel coordinates."""
    _number(angle)
    c,s = math.cos(angle), math.sin(angle)
    return Transform((c,s,-s,c,0,0))


@dataclass(frozen=True)
class Primitive:
    _json: str

    def __post_init__(self):
        # Validate a materialized copy; retain omitted identities for reusable templates.
        value = json.loads(self._json)
        validate_scene(materialize([value]))
        object.__setattr__(self, '_json', canonical(value))

    def to_dict(self):
        return json.loads(self._json)

    def with_style(self, **kwargs):
        value = self.to_dict()
        value['style'].update(style(**kwargs).to_dict())
        return Primitive(canonical(value))

    def transformed(self, transform):
        value = self.to_dict()
        value['transform'] = list((transform @ Transform(tuple(value['transform']))).matrix)
        return Primitive(canonical(value))


def _primitive(kind, geometry, *, id=None, name=None, style=None, transform=None,
               coordinates='inherit', clip=None, metadata=None, **styling):
    if style is not None and not isinstance(style, Style):
        raise TypeError('style must be a viz.Style')
    if transform is not None and not isinstance(transform, Transform):
        raise TypeError('transform must be a viz.Transform')
    attributes = {} if style is None else style.to_dict()
    attributes.update(Style(**{k: tuple(v) if k == 'dash' else v for k,v in styling.items()}).to_dict())
    value = {'kind':kind, 'name':name or kind, 'coordinates':coordinates, 'style':attributes,
             'transform':list((transform or Transform()).matrix), 'clip':None if clip is None else _box(clip),
             'metadata':{} if metadata is None else metadata, **geometry}
    if id is not None:
        value['id'] = id
    return Primitive(canonical(value))


def point(position, **options):
    return _primitive('point', {'position':_pair(position)}, **options)


def line(points, **options):
    return _primitive('line', {'points':[_pair(p) for p in points]}, **options)


def arrow(start, end, *, head_size=10, **options):
    return _primitive('arrow', {'points':[_pair(start),_pair(end)], 'head_size':head_size}, **options)


def polygon(points, **options):
    return _primitive('polygon', {'points':[_pair(p) for p in points]}, **options)


def rectangle(lower, upper, **options):
    return _primitive('rectangle', {'bounds':_box([*lower,*upper])}, **options)


def circle(center, radius=1, **options):
    return _primitive('circle', {'center':_pair(center), 'radii':[radius,radius]}, **options)


def disk(center, radius=1, **options):
    return _primitive('disk', {'center':_pair(center), 'radii':[radius,radius]}, **options)


def ellipse(center, radii, **options):
    return _primitive('ellipse', {'center':_pair(center), 'radii':_pair(radii)}, **options)


def path(commands, **options):
    """Typed M/L/Q/C/Z commands; raw SVG path strings are never accepted."""
    return _primitive('path', {'commands':[list(c) for c in commands]}, **options)


def bezier(points, **options):
    points = [_pair(p) for p in points]
    if len(points) not in (3,4):
        raise ValueError('a quadratic/cubic Bézier needs 3/4 control points')
    return path([['M',*points[0]], ['Q' if len(points)==3 else 'C',*[x for p in points[1:] for x in p]]], **options)


def text(label, position, *, math=True, offset=(0,0), anchor='middle', placement=None, **options):
    geometry={'text':label, 'position':_pair(position), 'math':math, 'offset':_pair(offset), 'anchor':anchor}
    if placement is not None:
        geometry['placement']=placement
    return _primitive('text', geometry, **options)


def annotation(label, target, *, position=None, offset=None, math=True,
               anchor='middle', placement='auto', head_size=10, target_gap=8, **options):
    """Place a label and its arrow together, keeping the arrow aimed at target.

    Coordinates use the containing frame; offset and arrow dimensions are pixels.
    An omitted position starts near target. Automatic layout may change the label
    position and arrow direction, but never the target.
    """
    if offset is None:
        offset=(64,-48) if position is None else (0,0)
    geometry = {'text':label, 'position':_pair(target if position is None else position),
                'math':math, 'offset':_pair(offset),
                'anchor':anchor, 'placement':placement,
                'leader':{'target':_pair(target), 'head_size':head_size, 'target_gap':target_gap}}
    options.setdefault('name', 'annotation')
    return _primitive('text', geometry, **options)


def _image_info(data):
    mime=''; width=height=0
    if len(data)>=33 and data.startswith(b'\x89PNG\r\n\x1a\n') and data[12:16]==b'IHDR':
        mime='image/png';width,height=struct.unpack('>II',data[16:24])
    elif data.startswith(b'\xff\xd8\xff'):
        mime='image/jpeg';i=2
        while i+4<=len(data):
            if data[i]!=255:
                break
            while i<len(data) and data[i]==255:
                i+=1
            if i>=len(data):
                break
            marker=data[i];i+=1
            if marker in (0xd8,0xd9) or 0xd0<=marker<=0xd7:
                continue
            if i+2>len(data):
                break
            length=int.from_bytes(data[i:i+2],'big')
            if length<2 or i+length>len(data):
                break
            if marker in (0xc0,0xc1,0xc2,0xc3,0xc5,0xc6,0xc7,0xc9,0xca,0xcb,0xcd,0xce,0xcf) and length>=8:
                height,width=struct.unpack('>HH',data[i+3:i+7]);break
            i+=length
    elif len(data)>=30 and data[:4]==b'RIFF' and data[8:12]==b'WEBP':
        mime='image/webp';chunk=data[12:16]
        if chunk==b'VP8X':
            width=int.from_bytes(data[24:27],'little')+1;height=int.from_bytes(data[27:30],'little')+1
        elif chunk==b'VP8L' and data[20]==47:
            bits=int.from_bytes(data[21:25],'little');width=(bits&0x3fff)+1;height=((bits>>14)&0x3fff)+1
        elif chunk==b'VP8 ' and data[23:26]==b'\x9d\x01\x2a':
            width=int.from_bytes(data[26:28],'little')&0x3fff;height=int.from_bytes(data[28:30],'little')&0x3fff
    if not mime or not 1<=width<=4096 or not 1<=height<=4096 or width*height>4_194_304:
        raise ValueError('image must be PNG/JPEG/WebP with dimensions <=4096 and <=4 million pixels')
    return mime,width,height


def image(source, lower, upper, **options):
    """Embed local raster bytes/file. Extents are in the node's coordinate frame."""
    if isinstance(source, bytes):
        data=source
    else:
        with Path(source).open('rb') as stream:
            data=stream.read(250_001)
    if len(data)>250_000:
        raise ValueError('embedded raster image exceeds 250 KB')
    mime,_,_ = _image_info(data)
    return _primitive('image', {'bounds':_box([*lower,*upper]),
                               'data':'data:'+mime+';base64,'+base64.b64encode(data).decode()}, **options)


def group(primitives, **options):
    return _primitive('group', {'children':[p.to_dict() for p in primitives]}, **options)


def materialize(nodes):
    """Assign deterministic path identities to unnamed primitive instances."""
    def visit(value, path):
        node = json.loads(canonical(value))
        node.setdefault('id', 'scene:'+path)
        if node.get('kind') == 'group':
            node['children'] = [visit(c,path+'.'+str(i)) for i,c in enumerate(node['children'])]
        return node
    return [visit(n,str(i)) for i,n in enumerate(nodes)]


def validate_scene(nodes):
    if not isinstance(nodes,list) or len(nodes)>512:
        raise ValueError('scene must be an array with at most 512 nodes')
    count=0; coordinates=0; image_pixels=0; identities=set()
    def visit(n, depth):
        nonlocal count, coordinates, image_pixels
        count+=1
        if count>512 or depth>16 or not isinstance(n,dict) or n.get('kind') not in KINDS:
            raise ValueError('scene node count/depth/type exceeds supported bounds')
        _text(n['id'],128);_text(n['name'])
        if not n['id'] or n['id'] in identities:
            raise ValueError('primitive identities must be nonempty and unique')
        identities.add(n['id'])
        frame=n['coordinates']
        if frame not in FRAMES or (depth and frame!='inherit'):
            raise ValueError('nested primitives inherit their group coordinate frame')
        validate_style(n['style'])
        Transform(tuple(n['transform']))
        if n['clip'] is not None:
            _box(n['clip'])
        if not isinstance(n['metadata'],dict):
            raise ValueError('primitive metadata must be a JSON object')
        if len(canonical(n['metadata']))>8192:
            raise ValueError('primitive metadata exceeds 8 KB')
        kind=n['kind']
        if kind in ('point','text'):
            _pair(n['position']); coordinates+=2
        if kind in ('line','polygon','arrow'):
            pts=n['points']
            if not isinstance(pts,list) or len(pts)<(3 if kind=='polygon' else 2) or (kind=='arrow' and len(pts)!=2):
                raise ValueError('invalid primitive point count')
            for p in pts:
                _pair(p)
            coordinates+=2*len(pts)
            if kind=='arrow' and (pts[0]==pts[1] or not 1<=_number(n['head_size'],100)<=100):
                raise ValueError('arrow head must be 1–100 pixels')
        if kind in ('rectangle','image'):
            _box(n['bounds']); coordinates+=4
        if kind in ('circle','ellipse','disk'):
            _pair(n['center']);r=_pair(n['radii']);coordinates+=4
            if min(r)<=0:
                raise ValueError('radii must be positive')
            if kind!='ellipse' and r[0]!=r[1]:
                raise ValueError('circle/disk radii must agree')
        if kind=='text':
            _text(n['text']);_pair(n['offset'])
            if n.get('placement','auto') not in ('auto','fixed'):
                raise ValueError('text placement must be auto or fixed')
            if type(n['math']) is not bool or n['anchor'] not in ('start','middle','end'):
                raise ValueError('invalid text options')
            if 'leader' in n:
                leader=n['leader']
                if not isinstance(leader,dict) or set(leader)!={'target','head_size','target_gap'}:
                    raise ValueError('invalid annotation leader')
                _pair(leader['target']); coordinates+=2
                if not 1<=_number(leader['head_size'],100)<=100 or not 0<=_number(leader['target_gap'],100)<=100:
                    raise ValueError('invalid annotation arrow dimensions')
        if kind=='path':
            commands=n['commands']
            if not isinstance(commands,list) or not commands or len(commands)>4096 or not isinstance(commands[0],list) or not commands[0] or commands[0][0]!='M':
                raise ValueError('a typed path must start with M')
            for command in commands:
                if not isinstance(command,list) or not command or command[0] not in {'M','L','Q','C','Z'}:
                    raise ValueError('invalid path command')
                if len(command)!=1+{'M':2,'L':2,'Q':4,'C':6,'Z':0}[command[0]]:
                    raise ValueError('invalid path command arity')
                for v in command[1:]:
                    _number(v,1e100)
                coordinates+=len(command)-1
        if kind=='image':
            data=n['data']
            if not isinstance(data,str) or len(data)>334_000:
                raise ValueError('invalid embedded image')
            m=re.fullmatch(r'data:(image/(?:png|jpeg|webp));base64,([A-Za-z0-9+/]*={0,2})',data)
            if not m:
                raise ValueError('external/active image content is forbidden')
            raw=base64.b64decode(m[2],validate=True)
            mime,width,height=_image_info(raw)
            image_pixels+=width*height
            if not raw or len(raw)>250_000 or mime!=m[1] or image_pixels>16_777_216:
                raise ValueError('invalid raster payload')
        if kind=='group':
            if not isinstance(n['children'],list):
                raise ValueError('invalid group children')
            for child in n['children']:
                visit(child,depth+1)
        if coordinates>16_384:
            raise ValueError('scene exceeds coordinate budget')
    for node in nodes:
        visit(node,0)
    return nodes
