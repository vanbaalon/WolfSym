"""Stage 1 public geometry API and canonical renderer integration."""
import json
import math
import subprocess
import shutil
import xml.etree.ElementTree as ET
from dataclasses import FrozenInstanceError
from pathlib import Path
import pytest
from wolfsymb import viz, symbol, sin
from examples.graphics_primitives import raster_tile, primitive_gallery

node=pytest.mark.skipif(shutil.which("node") is None, reason="Node required for canonical SVG export")


@node
def test_full_primitive_gallery_and_roundtrip():
    f=primitive_gallery()
    assert f.spec.to_dict()['schema']=='wolfsymb.visual/2'
    assert viz.Figure.from_json(f.to_json())==f
    svg=f.to_svg();ET.fromstring(svg)
    for kind in ('point','line','arrow','polygon','rectangle','circle','ellipse','disk','path','text','image','group'):
        assert f'data-kind="{kind}"' in svg
    assert 'data-mml-node' in svg
    report=f.diagnostics()
    assert report['quality']=='user_geometry'
    assert report['rasterized_layers']


@node
def test_styles_transforms_and_immutability():
    dashes=[3,2];s=viz.Style(stroke='red',dash=dashes)
    dashes.append(8)
    assert s.dash==(3,2)
    with pytest.raises(FrozenInstanceError):
        s.fill='blue'
    matrix=(viz.translate(2,3) @ viz.rotate(math.pi/2) @ viz.scale(2)).matrix
    a,b,c,d,e,f=matrix
    assert (a*1+c*0+e,b*1+d*0+f)==pytest.approx((2,5))
    p=viz.point((0,0));q=p.with_style(stroke='red').transformed(viz.translate(1,2))
    assert p.to_dict()['style']=={}
    assert q.to_dict()['transform'][-2:]==[1,2]
    child=viz.line([(0,0),(1,1)])
    fig=viz.graphics([viz.group([child],opacity=.5),child])
    assert fig.to_svg().count('opacity="0.5"')==1


@node
def test_curve_annotations_do_not_change_original_source_or_figure():
    x=symbol('x');original=viz.plot(sin(x),x=(-3,3))
    marked=original.with_primitives(viz.point((0,0),id='zero',metadata={'kind':'annotation'}))
    assert 'scene' not in original.spec.to_dict()
    assert marked.spec.to_dict()['layers']==original.spec.to_dict()['layers']
    assert 'data-scene-id="zero"' in marked.to_svg()
    assert marked.diagnostics()['quality']=='sampled'


@node
def test_equal_aspect_and_coordinate_frames():
    f=viz.graphics([viz.circle((0,0),1),viz.point((.5,.5),coordinates='panel'),viz.point((20,30),coordinates='pixel')],x=(-2,2),y=(-2,2))
    root=ET.fromstring(f.to_svg());ns={'s':'http://www.w3.org/2000/svg'}
    ellipse=root.find('.//s:ellipse',ns)
    assert float(ellipse.attrib['rx'])==pytest.approx(float(ellipse.attrib['ry']))
    circles=root.findall('.//s:circle',ns)
    assert circles[0].attrib['cx']=='447'  # center of the actual plot rectangle
    assert circles[1].attrib['cx']=='20' and circles[1].attrib['cy']=='30'


@pytest.mark.parametrize('factory',[
    lambda:viz.circle((0,0),-1),lambda:viz.point((float('nan'),0)),
    lambda:viz.line([(0,0)]),lambda:viz.polygon([(0,0),(1,1)]),
    lambda:viz.path([['M',0,0],['C',1,2]]),lambda:viz.path([['M',0,0],['<script>',0,0]]),
    lambda:viz.rectangle((1,1),(0,0)),lambda:viz.point((0,0),stroke='url(https://bad)'),
    lambda:viz.point((0,0),dash=(0,0)),lambda:viz.point((0,0),opacity=2),
    lambda:viz.image(b'<svg onload="x"/>',(0,0),(1,1)),
    lambda:viz.group([viz.point((0,0),coordinates='pixel')]),
])
def test_invalid_primitives_rejected(factory):
    with pytest.raises((ValueError,TypeError)):
        factory()


def test_identity_and_resource_limits():
    with pytest.raises(ValueError,match='unique'):
        viz.graphics([viz.point((0,0),id='same'),viz.point((1,1),id='same')])
    template=viz.circle((0,0),1)
    f=viz.graphics([template,template])
    assert len({n['id'] for n in f.spec.to_dict()['scene']})==2
    with pytest.raises(ValueError,match='coordinate budget'):
        viz.line([(i,0) for i in range(8193)])
    with pytest.raises(ValueError):
        viz.graphics([viz.point((0,0))]*513)
    p=viz.point((0,0))
    with pytest.raises(ValueError):
        for _ in range(17):
            p=viz.group([p])


@node
def test_plain_text_metadata_and_image_safety():
    f=viz.graphics([viz.text('<script>alert(1)</script>',(0,0),math=False),viz.image(raster_tile(),(0,0),(1,1))])
    svg=f.to_svg()
    assert '<script>' not in svg and '&lt;script&gt;' in svg
    root=ET.fromstring(svg)
    manifest=json.loads(root.find('{http://www.w3.org/2000/svg}metadata').text)
    assert manifest['rasterized_layers']==['scene:1']
    assert manifest['quality']=='user_geometry'


@node
def test_python_and_typescript_reject_malformed_scene_specs():
    original=viz.graphics([viz.point((0,0))]).spec.to_dict()
    for mutate in [lambda s:s['scene'][0].update(kind='script'),
                   lambda s:s['scene'][0].update(style={'onload':'alert(1)'}),
                   lambda s:s['scene'][0].update(transform=[1,2]),
                   lambda s:s.update(schema='wolfsymb.visual/1')]:
        spec=json.loads(json.dumps(original));mutate(spec)
        with pytest.raises(ValueError):
            viz.VisualSpec.from_dict(spec)
        runtime=Path(viz.__file__).with_name('_assets')/'export.cjs'
        result=subprocess.run([shutil.which('node'),str(runtime)],input=json.dumps(spec),capture_output=True,text=True)
        assert result.returncode!=0


@node
def test_images_have_dimension_limits_in_both_validators():
    import base64
    import struct
    payload=bytearray(raster_tile());payload[16:24]=struct.pack('>II',100000,100000)
    with pytest.raises(ValueError,match='dimensions'):
        viz.image(bytes(payload),(0,0),(1,1))
    spec=viz.graphics([viz.image(raster_tile(),(0,0),(1,1))]).spec.to_dict()
    spec['scene'][0]['data']='data:image/png;base64,'+base64.b64encode(payload).decode()
    with pytest.raises(ValueError):
        viz.VisualSpec.from_dict(spec)
    runtime=Path(viz.__file__).with_name('_assets')/'export.cjs'
    result=subprocess.run([shutil.which('node'),str(runtime)],input=json.dumps(spec),capture_output=True,text=True)
    assert result.returncode!=0


@node
def test_export_preserves_the_embedded_raster_manifest(tmp_path):
    pytest.importorskip('cairosvg')
    f=viz.graphics([viz.circle((0,0),1),viz.image(raster_tile(),(0,0),(1,1))])
    f.save(tmp_path/'scene.pdf')
    f.save(tmp_path/'scene.png')
    assert json.loads((tmp_path/'scene.pdf.manifest.json').read_text())['rasterized_layers']==['scene:1']
    assert json.loads((tmp_path/'scene.png.manifest.json').read_text())['rasterized_layers']==['figure']


def test_scene_fixture_conforms_to_published_json_schema():
    jsonschema=pytest.importorskip('jsonschema')
    root=Path(__file__).parents[2]
    schema=json.loads((root/'graphics/visualspec-v2.schema.json').read_text())
    jsonschema.Draft202012Validator.check_schema(schema)
    jsonschema.Draft202012Validator(schema).validate(primitive_gallery().spec.to_dict())


@node
def test_label_placement_clears_curve_and_fixed_option_is_preserved():
    x=symbol('x')
    source=viz.plot(sin(x),x=(-6,6))
    automatic=source.with_primitives(viz.text(r'\sin(0)=0',(2,.85),id='annotation'))
    original=automatic.spec.to_dict()['scene'][0]
    layout=automatic.diagnostics()['label_layout'][0]
    assert layout['moved'] and layout['conflicts']==0 and not layout['outside']
    assert original['position']==[2,.85]
    fixed=source.with_primitives(viz.text(r'\sin(0)=0',(2,.85),placement='fixed'))
    assert not fixed.diagnostics()['label_layout'][0]['moved']
    assert viz.Figure.from_json(fixed.to_json())==fixed
    with pytest.raises(ValueError):
        viz.text('x',(0,0),placement='unsupported')


@node
def test_annotation_moves_label_and_arrow_together_and_preserves_target():
    source=viz.plot(sin(symbol('x')),x=(-6,6))
    annotation=viz.annotation(r'\sin(0)=0',(0,0),position=(2,.85),id='callout')
    figure=source.with_primitives(viz.point((0,0),size=5),annotation)
    before=figure.to_json()
    layout=next(p for p in figure.diagnostics()['label_layout'] if p['id']=='callout')
    assert layout['moved'] and layout['conflicts']==0 and layout['leaderConflicts']==0
    assert math.dist(layout['leader']['points'][1],layout['leader']['target'])==pytest.approx(8)
    assert before==figure.to_json() and not source.spec.to_dict().get('scene')
    assert annotation.to_dict()['leader']['target']==[0,0]
    assert viz.Figure.from_json(before)==figure
    svg=figure.to_svg()
    assert 'data-annotation-leader' in svg and 'data-annotation-head' in svg
    assert '<title>' not in svg
    fixed=source.with_primitives(viz.annotation('x',(0,0),position=(2,.85),placement='fixed'))
    assert not fixed.diagnostics()['label_layout'][0]['moved']
    assert viz.annotation('x',(0,0)).to_dict()['offset']==[64,-48]
    jsonschema=pytest.importorskip('jsonschema')
    schema=json.loads((Path(__file__).parents[2]/'graphics/visualspec-v2.schema.json').read_text())
    jsonschema.Draft202012Validator(schema).validate(figure.spec.to_dict())


@pytest.mark.parametrize('options',[{'head_size':0},{'target_gap':-1},{'target_gap':101},{'head_size':float('nan')},{'target':(0,float('inf'))}])
def test_invalid_annotation_geometry_is_rejected(options):
    with pytest.raises(ValueError):
        viz.annotation('x',**{'target':(0,0),**options})
