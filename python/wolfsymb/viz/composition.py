"""Immutable figure composition with explicit parameter and camera bindings."""
from __future__ import annotations

from dataclasses import dataclass
import copy
import hashlib
import math

from .spec import VisualSpec, canonical, validate, _finite, _text
from .scale import spec_budget, PACKED_BYTES

PALETTE = ['#3067c9', '#b94d31', '#168574', '#8354ac', '#a17e17', '#bd4480', '#4e7c91', '#777777']


def _figure(spec):
    from . import Figure
    return Figure(VisualSpec.from_dict(spec))


def _spec(figure):
    from . import Figure
    if not isinstance(figure, Figure):
        raise TypeError('composition requires viz.Figure values')
    return figure.spec.to_dict()


def _identity(spec, record):
    return record.get('binding_identity') or hashlib.sha256(canonical([
        record.get('context_hash', sorted({l['source']['context_hash'] for l in spec['layers']})), record['id']
    ]).encode()).hexdigest()


def _signature(record):
    return canonical([record.get(k,False if k=='fixed' else None) for k in ('min', 'max', 'value', 'step', 'fixed', 'name', 'latex', 'choices')])


def _range(value):
    return (isinstance(value, list) and len(value) == 2
            and all(type(x) in (int, float) and math.isfinite(x) and abs(x) <= 1e100 for x in value)
            and value[1]-value[0] >= max(1, abs(value[0]), abs(value[1]))*1e-14)


@dataclass(frozen=True)
class ColorBar:
    _json: str

    def __post_init__(self):
        try:
            _validate_colorbar(self.to_dict())
        except (KeyError,TypeError,IndexError) as exc:
            raise ValueError('malformed colorbar') from exc

    def to_dict(self):
        import json
        return json.loads(self._json)


def colorbar(minimum, maximum, *, label='', colors=('#3067c9', '#f7f9fc', '#b94d31'), panels=()):
    """Declare a continuous scalar color mapping; panel IDs optionally scope it."""
    value={'domain':[minimum, maximum], 'label':label, 'colors':list(colors), 'panels':list(panels)}
    _validate_colorbar(value)
    return ColorBar(canonical(value))


def _validate_colorbar(bar):
    from .scene import validate_style
    if not isinstance(bar, dict) or not _range(bar['domain']):
        raise ValueError('invalid colorbar range')
    _text(bar['label'])
    if not isinstance(bar['colors'], list) or not 2 <= len(bar['colors']) <= 16:
        raise ValueError('colorbar requires 2–16 colors')
    for color in bar['colors']:
        validate_style({'stroke':color})
    if not isinstance(bar['panels'], list) or len(set(bar['panels'])) != len(bar['panels']):
        raise ValueError('invalid colorbar panel scope')
    for panel in bar['panels']:
        _text(panel, 128)


def overlay(*figures, shared_parameters=True, variable='position', title=None, **options):
    """Overlay leaf figures in one coordinate system without changing their sources.

    Independent variables bind by coordinate position. Use variable='identity'
    to require the same native independent symbol. Parameter controls share only
    matching identities and settings; shared_parameters=False isolates them.
    """
    if len(figures) == 1 and isinstance(figures[0], (list, tuple)):
        figures=tuple(figures[0])
    if not 1 <= len(figures) <= 16 or type(shared_parameters) is not bool or variable not in ('position','identity'):
        raise ValueError('invalid overlay arguments')
    specs=[_spec(f) for f in figures]
    if any(s.get('algebra') for s in specs):
        raise ValueError('algebra diagrams own their source identities; combine them using grid rather than overlay')
    if any(s.get('complex_analysis') for s in specs):
        raise ValueError('complex laboratories own their linked views; combine them using grid rather than overlay')
    if any(s['schema']=='wolfsymb.visual/5' for s in specs):
        if not all(s['schema']=='wolfsymb.visual/5' for s in specs):raise ValueError('2D and 3D overlay needs separate panels; use grid')
        from .three import overlay3d
        return overlay3d(figures,shared_parameters=shared_parameters,title=title,**options)
    if any(s['schema']=='wolfsymb.visual/3' for s in specs):
        raise ValueError('overlay accepts leaf figures; compose an overlay inside a grid or inset')
    result=copy.deepcopy(specs[0]); layers=[]; plots=[]; nodes=[]; inputs=[]; controls={}; origins=[]; hidden=[]
    config={};locator_records=[];probe_records=[];current_probes=[];selected=[]
    result.pop('interaction_history',None);result.pop('interaction',None);result.pop('interaction_state',None)
    axes=[s['inputs'][0] for s in specs if s['layers'] or s.get('plots')]
    scale_specs=[s.get('scales',{'x':{'type':'linear'},'y':{'type':'linear'}}) for s in specs]
    if any(s!=scale_specs[0] for s in scale_specs):raise ValueError('overlay scales must agree')
    axis_identities=[_identity(s,s['inputs'][0]) for s in specs if s['layers']]
    if variable=='identity' and len(set(axis_identities))>1:
        raise ValueError('overlay independent variables differ; use variable="position" to bind coordinates')
    if axes:
        inputs=[{**axes[0], 'id':'overlay:x'}]
    for index,s in enumerate(specs):
        mapping={s['inputs'][0]['id']:'overlay:x'} if s['layers'] else {}
        for record in s['inputs'][1:]:
            identity=_identity(s,record); key=identity if shared_parameters else (index,identity)
            if key in controls:
                current=controls[key]
                if _signature(current)!=_signature(record):
                    raise ValueError('conflicting shared parameter settings; use shared_parameters=False')
            else:
                current={**record, 'id':f'overlay:p{len(controls)}', 'binding_identity':identity}
                if not shared_parameters:
                    current['binding_identity']=hashlib.sha256(canonical([index,identity]).encode()).hexdigest()
                controls[key]=current; inputs.append(current)
            mapping[record['id']]=current['id']
        c=s.get('interaction',{})
        if c.get('selection_group'):
            if config.get('selection_group',c['selection_group'])!=c['selection_group']: raise ValueError('overlay selection groups must agree; configure selection after overlay')
            config['selection_group']=c['selection_group']
        for l in c.get('locators',[]): locator_records.append({**l,'id':f"overlay:{index}:{l['id']}",'x':mapping[l['x']],'y':mapping[l['y']]})
        for p in c.get('probes',[]): probe_records.append({**p,'id':f"overlay:{index}:{p['id']}"})
        for p in s.get('interaction_state',{}).get('probes',c.get('probes',[])): current_probes.append({**p,'id':f"overlay:{index}:{p['id']}"})
        sel=s.get('interaction_state',{}).get('selection')
        if sel: selected.extend(sel['ids'])
        if c.get('animation'):
            a={**c['animation'],'input':mapping[c['animation']['input']]}
            if config.get('animation',a)!=a: raise ValueError('overlay has conflicting animations; configure animation after overlay')
            config['animation']=a
        layer_map={}
        for layer in s['layers']:
            old=layer['id']; layer['id']=f'curve:{len(layers)}'; layer_map[old]=layer['id']
            if old in s.get('hidden_layers',[]):
                hidden.append(layer['id'])
            layer.setdefault('color', PALETTE[len(layers)%len(PALETTE)])
            for instruction in layer['program']:
                if instruction['op']=='input':
                    instruction['id']=mapping[instruction['id']]
            layers.append(layer)
        plot_map={}
        for plot in s.get('plots',[]):
            old=plot['id'];plot['id']=f'plot:{len(plots)}';plot_map[old]=plot['id']
            if old in s.get('hidden_layers',[]):hidden.append(plot['id'])
            parameter_map={r['id']:mapping[r['id']] for r in s['inputs'][1:]}
            if 'program' in plot:
                for instruction in plot['program']['instructions']:
                    if instruction['op']=='input' and instruction['id'] in parameter_map:instruction['id']=parameter_map[instruction['id']]
            for boundary in plot.get('boundaries',[]):
                for instruction in boundary['program']['instructions']:
                    if instruction['op']=='input' and instruction['id'] in mapping:instruction['id']=mapping[instruction['id']]
            plots.append(plot)
        scene_map={}
        def rename(node):
            node=copy.deepcopy(node); old=node['id']; node['id']=f'overlay:{index}:node:{len(scene_map)}'; scene_map[old]=node['id']
            if node['kind']=='group':
                node['children']=[rename(c) for c in node['children']]
            return node
        nodes.extend(rename(n) for n in s.get('scene',[]))
        origins.append({'figure_digest':figures[index].spec.digest,'inputs':mapping,'layers':layer_map,'plots':plot_map,'scene':scene_map,'data_context':s.get('data_context',{})})
    result.update(schema='wolfsymb.visual/4' if plots else 'wolfsymb.visual/2', layers=layers, scene=nodes, inputs=inputs,
                  axes=result.get('axes',True), aspect=result.get('aspect','auto'), clip_to_view=result.get('clip_to_view',True),
                  domain=[min(s['domain'][0] for s in specs),max(s['domain'][1] for s in specs)],
                  yrange=None if any(s['yrange'] is None for s in specs) else [min(s['yrange'][0] for s in specs),max(s['yrange'][1] for s in specs)],
                  overlay_sources=origins,hidden_layers=hidden)
    if plots and result['yrange'] is None:
        fixed=[s['yrange'] for s in specs if s['yrange'] is not None]
        if fixed:result['yrange']=[min(r[0] for r in fixed),max(r[1] for r in fixed)]
    if plots:result.update(plots=plots,scales=scale_specs[0],ticks=result.get('ticks',{}),units=result.get('units',{}),data_context=result.get('data_context',{}))
    if locator_records:config['locators']=locator_records
    if probe_records:config['probes']=probe_records
    if config:result['interaction']=config
    if current_probes or selected:result['interaction_state']={'probes':current_probes,'selection':{'group':config.get('selection_group','local'),'ids':list(dict.fromkeys(selected))} if selected else None}
    if title is not None:
        result['title']=title
    permitted={'xlabel','ylabel','theme','quality','width','height','yrange','domain','axes','aspect','clip_to_view'}
    if set(options)-permitted:
        raise TypeError('unsupported overlay options: '+', '.join(sorted(set(options)-permitted)))
    result.update(options)
    return _figure(result)


def _extract(figure, prefix, rect, name=None):
    """Flatten nested documents, preserving independently bound controls and links."""
    source=_spec(figure); x,y,w,h=rect
    if source['schema']!='wolfsymb.visual/3':
        return ([{'id':prefix, 'name':name or prefix, 'rect':rect, 'figure':source}], {}, {'x':[],'y':[]}, [])
    source_panels=source['panels']; left=min(p['rect'][0] for p in source_panels); top=min(p['rect'][1] for p in source_panels)
    width=max(p['rect'][0]+p['rect'][2] for p in source_panels)-left
    height=max(p['rect'][1]+p['rect'][3] for p in source_panels)-top
    ids={p['id']:f'{prefix}:{i}' for i,p in enumerate(source_panels)}; panels=[]; keys={}
    for panel in source_panels:
        a,b,c,d=panel['rect']; target=copy.deepcopy(panel)
        target.update(id=ids[panel['id']], name=(name+': ' if name else '')+panel['name'],
                      rect=[round(x+(a-left)*w/width),round(y+(b-top)*h/height),round(c*w/width),round(d*h/height)])
        panels.append(target)
    for binding in source['bindings']:
        for target in binding['targets']:
            keys[(ids[target['panel']],target['input'])]=(binding['identity'],binding['shared'],f'{prefix}:{binding["id"]}')
    links={axis:[[ids[p] for p in group] for group in source['links'][axis]] for axis in ('x','y')}
    bars=[{**bar,'panels':[ids[p] for p in bar['panels']] if bar['panels'] else list(ids.values())} for bar in source['colorbars']]
    return panels,keys,links,bars


def _three_legend(spec):
    if not spec.get('three'):return []
    from .three import _flatten
    return [{'id':n['id'],'label':n['label'],'color':n['style']['color'],'source':(n.get('program',{}).get('sources') or [{'expression_hash':n['id'],'context_hash':'user_geometry'}])[2 if n['kind']=='surface' else 0]} for n in _flatten(spec['three']['nodes']) if n['label'] and n['kind'] not in ('text','group')]


def _legend_entries(panels):
    entries=set()
    for panel in panels:
        for index,layer in enumerate([*panel['figure']['layers'],*panel['figure'].get('plots',[]),*_three_legend(panel['figure'])]):
            if not layer['label']:continue
            source=layer['source'] if 'source' in layer else layer.get('program',{}).get('sources',[{}])[0];entries.add((source.get('expression_hash'),source.get('context_hash'),layer['label'],layer.get('color',PALETTE[index%len(PALETTE)])))
    return len(entries)


def _guide_height(width, panels, legend, bars):
    columns=max(1,(width-32)//280)
    return (math.ceil(_legend_entries(panels)/columns)*34 if legend=='shared' else 0)+len(bars)*76+16


def _document(panels, keys, links, bars, *, width, guides_top, title, theme, legend, shared_parameters):
    colors={}; bindings=[]; groups={}
    for panel in panels:
        for layer in panel['figure']['layers']:
            key=(layer['source']['expression_hash'],layer['source']['context_hash'],layer['label'])
            if key not in colors:
                colors[key]=PALETTE[len(colors)%len(PALETTE)]
            layer.setdefault('color',colors[key])
        for record in panel['figure']['inputs'][1:]:
            identity,shared,scope=keys.get((panel['id'],record['id']),(_identity(panel['figure'],record),True,''))
            shared=shared and shared_parameters
            key=identity if shared else ((scope or panel['id'],record['id'] if not scope else '') if shared_parameters else (panel['id'],record['id']))
            if key in groups:
                binding=groups[key]
                if _signature(binding)!=_signature(record):
                    raise ValueError('conflicting shared parameter settings; use shared_parameters=False')
            else:
                binding={**{k:record[k] for k in ('name','latex','min','max','value','step')},'fixed':record.get('fixed',False),**({'choices':record['choices']} if 'choices' in record else {}),
                         'id':f'control:{len(bindings)}','identity':identity,'shared':shared,'targets':[]}
                groups[key]=binding; bindings.append(binding)
            binding['targets'].append({'panel':panel['id'],'input':record['id']})
    linked={p for axis in links.values() for group in axis for p in group}
    for panel in panels:
        if panel['id'] in linked:
            # A shared camera axis takes precedence over each panel's aspect lock.
            if panel['figure']['schema']=='wolfsymb.visual/1':
                panel['figure'].update(schema='wolfsymb.visual/2',scene=[],axes=True,clip_to_view=True)
            panel['figure']['aspect']='auto'
    document={'schema':'wolfsymb.visual/3','title':title,'theme':theme,'width':width,
              'height':guides_top+_guide_height(width,panels,legend,bars),'guides_top':guides_top,
              'panels':panels,'bindings':bindings,'links':links,'legend':legend,'colorbars':bars,'active':panels[0]['id']}
    return _figure(document)


def grid(figures, *, columns=None, sharex=False, sharey=False, shared_parameters=True,
         legend='shared', colorbars=(), names=None, width=1200, height=None, gap=16, title='', theme=None):
    """Arrange figures/documents in a grid. sharex/sharey: False, True, 'row', 'column'.

    A rectangular nested list declares rows; a flat list uses columns (default 2).
    None leaves an empty cell. width/height describe the whole exported document.
    """
    items=list(figures)
    if not items:
        raise ValueError('grid requires at least one figure')
    if any(isinstance(item,(list,tuple)) for item in items):
        if columns is not None or not all(isinstance(row,(list,tuple)) for row in items) or len({len(row) for row in items})!=1 or not items[0]:
            raise ValueError('nested grids must have rectangular rows; omit columns')
        cells=[list(row) for row in items]; columns=len(cells[0])
    else:
        columns=min(2,len(items)) if columns is None else columns
        if type(columns) is not int or not 1<=columns<=16:
            raise ValueError('columns must be an integer in [1,16]')
        cells=[items[i:i+columns]+[None]*max(0,columns-len(items[i:i+columns])) for i in range(0,len(items),columns)]
    if type(width) is not int or not 240<=width<=4800 or type(gap) is not int or not 0<=gap<=100 or type(shared_parameters) is not bool:
        raise ValueError('invalid grid dimensions or sharing policy')
    count=sum(f is not None for row in cells for f in row)
    if not 1<=count<=16 or (names is not None and len(names)!=count):
        raise ValueError('grid requires 1–16 figures and one name per nonempty cell')
    panels=[]; keys={}; links={'x':[],'y':[]}; bars=[]; slots=[]; index=0
    top=48 if title else 16; cell_width=(width-32-gap*(columns-1))//columns
    # First flatten at a provisional row height; requested total height is fitted below.
    for row,values in enumerate(cells):
        for column,figure in enumerate(values):
            if figure is None:
                continue
            prefix=f'panel:{index}'; name=None if names is None else names[index]
            extracted,newkeys,newlinks,newbars=_extract(figure,prefix,[16+column*(cell_width+gap),top+row*(360+gap),cell_width,360],name)
            panels.extend(extracted); keys.update(newkeys); bars.extend(newbars)
            for axis in links:
                links[axis].extend(newlinks[axis])
            slots.append((row,column,[p['id'] for p in extracted])); index+=1
    for axis,sharing in [('x',sharex),('y',sharey)]:
        if not (type(sharing) is bool or sharing in ('row','column')):
            raise ValueError('axis sharing must be False, True, row or column')
        if sharing:
            # Insets keep independent cameras unless explicitly linked in their source document.
            groups={}
            for row,column,ids in slots:
                group=row if sharing=='row' else column if sharing=='column' else 0
                groups.setdefault(group,[]).extend(p for p in ids if not next(n for n in panels if n['id']==p).get('inset',False))
            merged=[]
            for group in [*links[axis],*[g for g in groups.values() if len(g)>1]]:
                connected=[g for g in merged if set(g)&set(group)]
                merged=[g for g in merged if g not in connected]
                merged.append(list(dict.fromkeys([p for g in [*connected,group] for p in g])))
            links[axis]=merged
    for bar in colorbars:
        if not isinstance(bar,ColorBar):
            raise TypeError('colorbars must contain viz.ColorBar values')
        bars.append(bar.to_dict())
    # Assign colors before estimating shared legend rows.
    colors={}
    for panel in panels:
        for layer in panel['figure']['layers']:
            key=(layer['source']['expression_hash'],layer['source']['context_hash'],layer['label'])
            colors.setdefault(key,PALETTE[len(colors)%len(PALETTE)])
            layer.setdefault('color',colors[key])
    row_height=360
    if height is not None:
        if type(height) is not int:
            raise ValueError('height must be an integer')
        row_height=(height-top-16-_guide_height(width,panels,legend,bars)-gap*(len(cells)-1))//len(cells)
        scale=row_height/360
        for panel in panels:
            x,y,w,h=panel['rect']; row=next(r for r,c,ids in slots if panel['id'] in ids)
            panel['rect']=[x,round(top+row*(row_height+gap)+(y-top-row*(360+gap))*scale),w,round(h*scale)]
    bottom=top+len(cells)*row_height+gap*(len(cells)-1)+16
    return _document(panels,keys,links,bars,width=width,guides_top=bottom,title=title,
                     theme=theme or panels[0]['figure']['theme'],legend=legend,shared_parameters=shared_parameters)


def inset(base, detail, *, bounds=(.55,.08,.4,.55), shared_parameters=True, legend='shared', title='', colorbars=()):
    """Place detail inside base. bounds=(left,bottom,width,height) in the base plot area."""
    base_spec=_spec(base)
    if base_spec['schema']=='wolfsymb.visual/3':
        raise ValueError('inset base must be a leaf figure; put the resulting inset in a grid')
    if len(bounds)!=4 or any(type(v) not in (int,float) or not math.isfinite(v) for v in bounds):
        raise ValueError('invalid inset bounds')
    a,b,c,d=bounds
    if min(a,b)<0 or min(c,d)<=0 or a+c>1 or b+d>1 or type(shared_parameters) is not bool:
        raise ValueError('inset bounds must fit the base plot area')
    width=base_spec['width']+32; top=48 if title else 16; base_rect=[16,top,base_spec['width'],base_spec['height']]
    panels,keys,links,bars=_extract(base,'main',base_rect,'Main')
    # Insets use the plotting rectangle, excluding the base title and axis labels.
    pw=base_spec['width']-110; ph=base_spec['height']-134
    rect=[round(16+82+a*pw),round(top+70+(1-b-d)*ph),round(c*pw),round(d*ph)]
    extracted,newkeys,newlinks,newbars=_extract(detail,'detail',rect,'Detail')
    for panel in extracted:
        panel['inset']=True
    panels.extend(extracted); keys.update(newkeys); bars.extend(newbars)
    for axis in links:
        links[axis].extend(newlinks[axis])
    for bar in colorbars:
        if not isinstance(bar,ColorBar):
            raise TypeError('colorbars must contain viz.ColorBar values')
        bars.append(bar.to_dict())
    return _document(panels,keys,links,bars,width=width,guides_top=top+base_spec['height']+16,
                     title=title,theme=base_spec['theme'],legend=legend,shared_parameters=shared_parameters)


def validate_document(document):
    if len(canonical(document).encode())>spec_budget(document):
        raise ValueError('VisualSpec exceeds 1 MB')
    _text(document['title'])
    if document['theme'] not in ('paper','explore','dark','talk') or document['legend'] not in ('shared','panel','none'):
        raise ValueError('invalid document theme or legend policy')
    if any(type(document[k]) is not int or not 240<=document[k]<=4800 for k in ('width','height')):
        raise ValueError('document dimensions must be integers in [240,4800]')
    if type(document['guides_top']) is not int or not 0<=document['guides_top']<=document['height']:
        raise ValueError('invalid guide position')
    panels=document['panels']
    if not isinstance(panels,list) or not 1<=len(panels)<=16:
        raise ValueError('document requires 1–16 panels')
    ids=set(); inputs={}; total_layers=0; total_nodes=0
    def nodes(scene):
        return sum(1+(nodes(n['children']) if n['kind']=='group' else 0) for n in scene)
    for panel in panels:
        _text(panel['id'],128); _text(panel['name'],128)
        if not panel['id'] or panel['id'] in ids:
            raise ValueError('duplicate panel identity')
        ids.add(panel['id']); rect=panel['rect']
        if (not isinstance(rect,list) or len(rect)!=4 or any(type(x) is not int for x in rect)
            or min(rect[:2])<0 or rect[2]<(160 if panel.get('inset',False) else 240) or rect[3]<(140 if panel.get('inset',False) else 200) or rect[2]>2400 or rect[3]>2400
            or rect[0]+rect[2]>document['width'] or rect[1]+rect[3]>document['guides_top']):
            raise ValueError('panels must fit the document (minimum 240×200, or 160×140 for insets; maximum 2400×2400); enlarge the layout or inset')
        if panel.get('inset',False) not in (True,False):
            raise ValueError('invalid inset flag')
        if panel['figure'].get('schema') not in ('wolfsymb.visual/1','wolfsymb.visual/2','wolfsymb.visual/4','wolfsymb.visual/5'):
            raise ValueError('documents contain leaf figures only')
        if panel['figure'].get('algebra') and (rect[2]<640 or rect[3]<420):
            raise ValueError('algebra panels need at least 640×420 pixels')
        if panel['figure'].get('complex_analysis') and (rect[2]<760 or rect[3]<600):
            raise ValueError('complex laboratory panels need 760×600 pixels; enlarge the grid')
        validate(panel['figure']); total_layers+=len(panel['figure']['layers'])+len(panel['figure'].get('plots',[])); total_nodes+=nodes(panel['figure'].get('scene',[]))
        inputs[panel['id']]={v['id']:v for v in panel['figure']['inputs'][1:]}
    if sum(p.get("packed",{}).get("bytes",0) for panel in panels for p in panel["figure"].get("plots",[])) > PACKED_BYTES:
        raise ValueError("document packed buffers exceed 8 MiB")
    if total_layers>64 or total_nodes>2048:
        raise ValueError('document exceeds 64 curves or 2048 scene nodes')
    if document['active'] not in ids:
        raise ValueError('unknown active panel')
    if not isinstance(document['bindings'],list) or len(document['bindings'])>64:
        raise ValueError('document exceeds 64 controls')
    binding_ids=set(); assigned=set()
    for binding in document['bindings']:
        for field in ('id','identity','name','latex'):
            _text(binding[field],128 if field in ('id','identity') else 4096)
        if not binding['id'] or binding['id'] in binding_ids or type(binding['shared']) is not bool or type(binding['fixed']) is not bool:
            raise ValueError('invalid control identity or policy')
        binding_ids.add(binding['id'])
        if not isinstance(binding['targets'],list) or not binding['targets']:
            raise ValueError('control requires targets')
        for target in binding['targets']:
            key=(target['panel'],target['input'])
            if key in assigned or target['panel'] not in ids or target['input'] not in inputs[target['panel']]:
                raise ValueError('duplicate or unknown control target')
            assigned.add(key)
            if _signature(binding)!=_signature(inputs[target['panel']][target['input']]):
                raise ValueError('control settings disagree with panel input')
    if assigned!={(p,i) for p,values in inputs.items() for i in values}:
        raise ValueError('every parameter must have exactly one binding')
    links=document['links']
    if not isinstance(links,dict) or set(links)!=set(('x','y')):
        raise ValueError('invalid camera links')
    for axis,groups in links.items():
        linked=set()
        if not isinstance(groups,list) or len(groups)>8:
            raise ValueError('too many camera link groups')
        for group in groups:
            if not isinstance(group,list) or len(group)<2 or len(set(group))!=len(group) or set(group)-ids or set(group)&linked:
                raise ValueError('overlapping or unknown camera link targets')
            linked.update(group)
            if any(p['figure'].get('aspect','auto')!='auto' for p in panels if p['id'] in group):
                raise ValueError('linked axes require automatic aspect')
            if any(p['figure'].get('three') for p in panels if p['id'] in group):raise ValueError('shared 2D axes cannot include 3D panels')
            scales=[p['figure'].get('scales',{}).get(axis,{'type':'linear'}) for p in panels if p['id'] in group]
            if any(s!=scales[0] for s in scales):raise ValueError('linked axes require matching scale semantics')
    if not isinstance(document['colorbars'],list) or len(document['colorbars'])>4:
        raise ValueError('document supports at most four colorbars')
    for bar in document['colorbars']:
        _validate_colorbar(bar)
        if set(bar['panels'])-ids:
            raise ValueError('unknown colorbar panel')
    if document['guides_top']+_guide_height(document['width'],panels,document['legend'],document['colorbars'])>document['height']:
        raise ValueError('document guides do not fit')
    if 'interaction_history' in document:
        from .interaction import validate_history
        validate_history(document,document['interaction_history'])
    return document
