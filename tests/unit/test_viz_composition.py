"""Composition identity, immutable source binding and portable document exports."""
import copy
import json
from pathlib import Path
import re
import shutil
import subprocess
import xml.etree.ElementTree as ET

import pytest
from wolfsymb import viz, symbols, sin, cos
from examples.graphics_composition import figures
from examples.graphics_primitives import raster_tile

node=pytest.mark.skipif(shutil.which('node') is None, reason='Node required for canonical SVG export')


def pair():
    x,a=symbols('x a'); options={'parameters':{a:viz.slider(.25,3,value=1)}}
    return viz.explore(sin(a*x),x=(-6,6),**options),viz.explore(cos(a*x),x=(-4,4),**options)


@node
def test_overlay_preserves_sources_and_namespaces_reused_identities():
    f,g=pair(); mark=viz.annotation('0',(0,0),id='same')
    f=f.with_primitives(mark); g=g.with_primitives(mark)
    before=[f.to_json(),g.to_json()]; result=viz.overlay(f,g); s=result.spec.to_dict()
    assert [f.to_json(),g.to_json()]==before
    assert len(s['inputs'])==2 and s['domain']==[-6,6]
    assert len({p['id'] for p in s['scene']})==2
    assert [l['source'] for l in s['layers']]==[f.spec.to_dict()['layers'][0]['source'],g.spec.to_dict()['layers'][0]['source']]
    assert len({l['color'] for l in s['layers']})==2
    assert all(n['id'] in {v['id'] for v in s['inputs']} for l in s['layers'] for n in l['program'] if n['op']=='input')
    assert len(s['overlay_sources'])==2
    assert viz.Figure.from_json(result.to_json())==result
    assert len(result.diagnostics()['layers'])==2


def test_overlay_binds_axis_role_without_aliasing_a_parameter():
    x,t=symbols('x t')
    f=viz.plot(sin(x),x=(-2,2))
    g=viz.plot(cos(t*x),variable=t,domain=(-2,2),parameters={x:viz.slider(.5,2,value=1)})
    overlay=viz.overlay(f,g).spec.to_dict()
    assert overlay['inputs'][0]['id']!=overlay['inputs'][1]['id']
    assert len({n['id'] for n in overlay['layers'][1]['program'] if n['op']=='input'})==2
    with pytest.raises(ValueError,match='independent variables differ'):
        viz.overlay(f,g,variable='identity')


def test_conflicting_controls_require_explicit_independence():
    f,g=pair(); spec=g.spec.to_dict();spec['inputs'][1]['max']=4;g=viz.Figure(viz.VisualSpec.from_dict(spec))
    for constructor in (viz.overlay,lambda *f,**kw:viz.grid(f,**kw)):
        with pytest.raises(ValueError,match='conflicting shared parameter'):
            constructor(f,g)
        independent=constructor(f,g,shared_parameters=False).spec.to_dict()
        assert len(independent['bindings'] if independent['schema']=='wolfsymb.visual/3' else independent['inputs'][1:])==2


def test_grid_links_rows_and_columns_and_preserves_nested_independent_controls():
    f,g=pair()
    document=viz.grid([[f,g],[g,f]],sharex='column',sharey='row',names=['A','B','C','D'])
    s=document.spec.to_dict()
    assert s['links']=={'x':[['panel:0','panel:2'],['panel:1','panel:3']],'y':[['panel:0','panel:1'],['panel:2','panel:3']]}
    assert len(s['bindings'])==1 and len(s['bindings'][0]['targets'])==4
    independent=viz.grid([f,g],shared_parameters=False)
    nested=viz.grid([independent,f],width=1800).spec.to_dict()
    assert len(nested['bindings'])==3
    assert len({p['id'] for p in nested['panels']})==3
    assert viz.Figure.from_json(document.to_json())==document
    with pytest.raises(ValueError,match='add primitives to a panel'):
        document.with_primitives(viz.point((0,0)))


@node
def test_nested_inset_avoids_occluding_callout_and_exports_unique_svg_ids():
    f=figures()['composition'];spec=f.spec.to_dict();before=f.to_json();report=f.diagnostics()
    assert len(report['panels'])==5 and len(spec['bindings'])==1
    assert sum(bool(p.get('inset')) for p in spec['panels'])==1
    annotations=[a for p in report['panels'] for a in p['label_layout'] if a.get('leader')]
    assert annotations and all(a['conflicts']==0 for a in annotations)
    svg=f.to_svg();root=ET.fromstring(svg)
    ids=[e.attrib['id'] for e in root.iter() if 'id' in e.attrib]
    assert len(ids)==len(set(ids))
    assert set(re.findall(r'url\(#([^)]*)\)',svg))<=set(ids)
    assert 'data-colorbar' in svg and 'data-annotation-leader' in svg
    assert '<foreignObject' not in svg and '<script' not in svg
    assert before==f.to_json()


@node
def test_document_raster_manifest_qualifies_repeated_scene_ids(tmp_path):
    picture=viz.graphics([viz.image(raster_tile(),(0,0),(1,1),id='tile')])
    combined=viz.grid([picture,picture],legend='none')
    assert combined.diagnostics()['rasterized_layers']==['panel:0/tile','panel:1/tile']
    pytest.importorskip('cairosvg')
    combined.save(tmp_path/'composed.pdf');combined.save(tmp_path/'composed.png')
    manifest=json.loads((tmp_path/'composed.pdf.manifest.json').read_text())
    assert manifest['rasterized_layers']==['panel:0/tile','panel:1/tile']
    assert (tmp_path/'composed.pdf').read_bytes().startswith(b'%PDF')
    assert (tmp_path/'composed.png').read_bytes().startswith(b'\x89PNG')


@pytest.mark.parametrize('mutate',[
    lambda s:s['panels'][1].update(id=s['panels'][0]['id']),
    lambda s:s['panels'][0].update(rect=[0,0,10**8,500]),
    lambda s:s['panels'][0].update(figure={'schema':'wolfsymb.visual/3'}),
    lambda s:s['bindings'][0]['targets'].append(s['bindings'][0]['targets'][0]),
    lambda s:s['bindings'][0].update(value=2),
    lambda s:s['links']['x'].append(['panel:0','missing']),
    lambda s:s['links'].update(x=[['panel:0','panel:1'],['panel:0','panel:1']]),
    lambda s:s.update(bindings=[]),
    lambda s:s.update(active='missing'),
    lambda s:s.update(colorbars=[{'domain':[0,1],'label':'x','colors':['url(https://bad)','red'],'panels':[]}]),
    lambda s:s.update(colorbars=[{'domain':[0,1],'label':'x','colors':['blue','red'],'panels':['missing']}]),
    lambda s:s.update(guides_top=s['height']),
])
def test_malformed_documents_rejected_in_python_and_browser_runtime(mutate):
    s=viz.grid(pair()).spec.to_dict();mutate(s)
    with pytest.raises(ValueError):
        viz.VisualSpec.from_dict(s)
    if shutil.which('node'):
        asset=Path(viz.__file__).with_name('_assets')/'export.cjs'
        result=subprocess.run(['node',str(asset)],input=json.dumps(s),capture_output=True,text=True)
        assert result.returncode!=0


@pytest.mark.parametrize('factory',[
    lambda:viz.grid([]), lambda:viz.grid([[pair()[0]],[pair()[1],None]]),
    lambda:viz.grid(pair(),width=300), lambda:viz.grid(pair(),sharex='bad'),
    lambda:viz.inset(pair()[0],pair()[1],bounds=(.8,.8,.5,.5)),
    lambda:viz.colorbar(1,0),lambda:viz.colorbar(0,1,colors=('blue',)),
    lambda:viz.ColorBar('{}'),lambda:viz.overlay(*([pair()[0]]*9)),
])
def test_composition_api_rejects_unsupported_or_too_small_layouts(factory):
    with pytest.raises((ValueError,TypeError)):
        factory()


def test_published_document_schema_covers_gallery():
    jsonschema=pytest.importorskip('jsonschema')
    schema=json.loads((Path(__file__).parents[2]/'graphics/visualspec-v3.schema.json').read_text())
    jsonschema.Draft202012Validator.check_schema(schema)
    validator=jsonschema.Draft202012Validator(schema)
    for figure in figures().values():
        if figure.spec.to_dict()['schema']=='wolfsymb.visual/3':
            validator.validate(figure.spec.to_dict())
