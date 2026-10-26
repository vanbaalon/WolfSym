"""Web-first, kernel-independent graphics for WolfSymb.

>>> from wolfsymb import symbols, sin
>>> from wolfsymb import viz
>>> x, a = symbols('x a')
>>> fig = viz.explore(sin(a*x), x=(-6, 6), parameters={a: viz.slider(.1, 3, value=1)})
>>> fig.save('figure.html')  # offline sliders, pan, zoom, inspect and vector labels
"""
from __future__ import annotations

from dataclasses import dataclass
import base64
import hashlib
import html
from pathlib import Path
import shutil
import subprocess
import tempfile
import webbrowser
import json
import xml.etree.ElementTree as ET

from .. import api
from .._core import Expr
from .compiler import compile_curve
from .spec import VisualSpec, _finite

__all__ = ['plot', 'explore', 'slider', 'Slider', 'Figure', 'VisualSpec', 'graphics']
_ASSETS = Path(__file__).with_name('_assets')


@dataclass(frozen=True)
class Slider:
    minimum: float
    maximum: float
    value: float
    step: float | None

    def __post_init__(self):
        for v in (self.minimum, self.maximum, self.value):
            _finite(v)
        if not self.minimum < self.maximum or not self.minimum <= self.value <= self.maximum or (self.step is not None and self.step <= 0):
            raise ValueError('invalid slider bounds, value, or step')
        if self.step is not None:
            _finite(self.step)
            offset = (self.value-self.minimum)/self.step
            if abs(offset-round(offset)) > 1e-8:
                raise ValueError('initial slider value must align with its explicit step')


def _coordinate(value):
    if isinstance(value, bool):
        raise ValueError('booleans are not numerical coordinates')
    if isinstance(value, Expr):
        if api.free_symbols(value):
            raise ValueError('axis coordinates and control bounds must be real constants')
        value = float(api.evaluate(value, backend='arb', digits=20))
    else:
        value = float(value)
    _finite(value)
    return value


def slider(minimum, maximum, *, value=None, step=None):
    return Slider(_coordinate(minimum), _coordinate(maximum), _coordinate(minimum if value is None else value),
                  None if step is None else _coordinate(step))


def plot(expressions, *, variable=None, domain=None, parameters=None, exclusions=(),
         title='', xlabel=None, ylabel='f(x)', labels=None, theme='paper', quality='adaptive',
         width=840, height=500, yrange=None, xscale='linear', yscale='linear', ticks=None, units=None, **ranges):
    """Create a portable figure from native expressions, never executable callbacks.

    Use ``plot(f, x=(-3, 3))`` or ``plot(f, variable=x, domain=(-3, 3))``.
    Explicit ``variable`` preserves symbols with assumptions. Parameters are
    keyed by native symbols and may be Slider values or fixed real numbers.
    Exclusions lost during earlier kernel simplification must be supplied here.
    """
    exprs = list(expressions) if isinstance(expressions, (list, tuple)) else [expressions]
    if not 1 <= len(exprs) <= 8:
        raise ValueError('expected 1–8 expressions')
    if ranges:
        if len(ranges) != 1 or variable is not None or domain is not None:
            raise ValueError('supply one named range, or variable= and domain=')
        name, domain = next(iter(ranges.items()))
        candidates = {s for e in exprs if isinstance(e, Expr) for s in api.free_symbols(e) if s.name == name}
        if len(candidates) > 1:
            raise ValueError('ambiguous symbol name; use variable=')
        variable = next(iter(candidates)) if candidates else api.symbol(name, context=exprs[0].context if isinstance(exprs[0], Expr) else None)
    if not isinstance(variable, Expr) or not variable.is_symbol() or domain is None:
        raise ValueError('supply a native variable and finite domain')
    if len(exprs) == 1 and not parameters:
        from .hypergeometric import delegate_plot
        delegated = delegate_plot(exprs, variable, domain, {
            'title': title or None, 'width': width if width != 840 else None,
            'height': height if height != 500 else None, 'exclusions': list(exclusions) or None})
        if delegated is not None:  # a hypergeometric head: sampled by the fast path (the browser cannot evaluate it)
            return delegated
    parameters = parameters or {}
    inputs = {variable: api.digest(variable)}
    records = [{'id': inputs[variable], 'name': variable.name, 'latex': api.latex(variable)}]
    for symbol, control in parameters.items():
        if not isinstance(symbol, Expr) or not symbol.is_symbol() or symbol.context != variable.context or symbol == variable:
            raise ValueError('parameter keys must be distinct native symbols in the figure context')
        fixed = not isinstance(control, Slider)
        if fixed:
            value = _coordinate(control)
            # Fixed inputs use a narrow valid control interval and carry a fixed flag.
            span = max(1, abs(value)*.01)
            control = Slider(value-span, value+span, value, None)
        inputs[symbol] = api.digest(symbol)
        records.append({'id': inputs[symbol], 'name': symbol.name, 'latex': api.latex(symbol),
                        'context_hash': symbol.context.id,
                        'min': control.minimum, 'max': control.maximum, 'value': control.value,
                        'step': control.step, 'fixed': fixed, **({'choices':control.choices} if hasattr(control,'choices') else {})})
    if labels is not None and len(labels) != len(exprs):
        raise ValueError('labels must match the number of curves')
    def typed_head(e):
        return isinstance(e,Expr) and ((e.kind=='call' and e.head.name in ('and','or','piecewise','min','max') and e.head.arity==-1) or (e.kind=='call' and e.head.is_builtin and e.head.name in ('re','im','conjugate','abs','arg','atan2','floor','ceil','sign','min','max','lt','le','eq','ne','not','true','false')) or any(typed_head(v) for v in e.args))
    if xscale!='linear' or yscale!='linear' or ticks or units or any(typed_head(e) for e in exprs):
        from .scientific import _parametric
        views=[_parametric([variable,e],t=domain,variable=variable,parameters=parameters,complex=True,_cartesian=True,xrange=domain,yrange=yrange,
                           title=title,xlabel=xlabel or api.latex(variable),ylabel=ylabel,width=width,height=height,theme=theme,
                           label=labels[i] if labels else None,xscale=xscale,yscale=yscale,ticks=ticks,units=units) for i,e in enumerate(exprs)]
        if exclusions:raise ValueError('explicit exclusions on nonlinear curves require source guards or explicit dataset gaps')
        return views[0] if len(views)==1 else overlay(*views)
    declared_exclusions = [_coordinate(v) for v in exclusions]
    layers = []
    for i, expr in enumerate(exprs):
        curve = compile_curve(expr, variable, inputs)
        curve.update(id=f'curve:{i}', label=labels[i] if labels is not None else curve['source']['latex'],
                     exclusions=declared_exclusions)
        layers.append(curve)
    spec = VisualSpec.from_dict({
        'schema': 'wolfsymb.visual/1', 'title': title, 'xlabel': api.latex(variable) if xlabel is None else xlabel,
        'ylabel': ylabel, 'domain': [_coordinate(v) for v in domain], 'yrange': [_coordinate(v) for v in yrange] if yrange is not None else None,
        'width': width, 'height': height, 'inputs': records, 'layers': layers, 'theme': theme, 'quality': quality,
        'provenance': {'compiler': 'wolfsymb-browser/0.1', 'precision_bits': 53, 'trust': 'sampled',
                       'domain_policy': 'retained-expression-guards-plus-declared-exclusions',
                       'warning': 'Earlier discarded analytic restrictions cannot be reconstructed.'},
    })
    return Figure(spec)


def explore(expressions, *, parameters, **options):
    """Plot with bounded controls, evaluated entirely in the browser."""
    return plot(expressions, parameters=parameters, **options)


@dataclass(frozen=True)
class Figure:
    spec: VisualSpec

    def __repr__(self):
        s=self.spec.to_dict()
        return f"Figure({s['schema']}, {s['width']}×{s['height']}, {self.spec.digest[:12]})"

    def with_primitives(self, *primitives):
        """Return a new figure with scene annotations; preserve the original figure."""
        if self.spec.to_dict()['schema']=='wolfsymb.visual/5':
            from .three import Primitive3D,materialize3d
            spec=self.spec.to_dict()
            if len(primitives)==1 and isinstance(primitives[0],(list,tuple)):primitives=tuple(primitives[0])
            if not all(isinstance(p,Primitive3D) for p in primitives):raise TypeError('3D figures need 3D primitives')
            spec['three']['nodes']=materialize3d([*spec['three']['nodes'],*primitives])
            return Figure(VisualSpec.from_dict(spec))
        from .scene import materialize
        if len(primitives) == 1 and isinstance(primitives[0], (list, tuple)):
            primitives = tuple(primitives[0])
        spec = self.spec.to_dict()
        if spec['schema'] == 'wolfsymb.visual/3':
            raise ValueError('add primitives to a panel before composing the document')
        spec.update(schema='wolfsymb.visual/4' if spec.get('plots') else 'wolfsymb.visual/2')
        spec.setdefault('axes', True)
        spec.setdefault('aspect', 'auto')
        spec.setdefault('clip_to_view', True)
        spec['scene'] = materialize([*spec.get('scene', []), *[p.to_dict() for p in primitives]])
        return Figure(VisualSpec.from_dict(spec))

    def interact(self, **options):
        """Add portable locators, probes, linked selection and animation."""
        from .interaction import interact
        return interact(self, **options)

    def to_json(self):
        return self.spec.to_json()

    @classmethod
    def from_json(cls, text):
        return cls(VisualSpec.from_json(text))

    def to_html(self):
        """A complete offline document. MathJax and its SVG glyphs are bundled."""
        runtime = (_ASSETS/'wolfviz.js').read_text()
        # Inline script delimiters in vendor comments must not terminate script elements.
        runtime = runtime.replace('</script', '<\\/script')
        digest = base64.b64encode(hashlib.sha256(runtime.encode()).digest()).decode()
        payload = self.to_json().replace('<', '\\u003c').replace('>', '\\u003e').replace('&', '\\u0026')
        csp = f"default-src 'none'; script-src 'sha256-{digest}' 'wasm-unsafe-eval'; style-src 'unsafe-inline'; img-src blob: data:; font-src data:; connect-src 'none'; worker-src blob:; base-uri 'none'; form-action 'none'"
        return ('<!doctype html><html lang="en"><head><meta charset="utf-8">'
                '<meta name="viewport" content="width=device-width,initial-scale=1">'
                f'<meta http-equiv="Content-Security-Policy" content="{html.escape(csp, quote=True)}">'
                '<title>WolfSymb · interactive figure</title></head><body>'
                f'<script type="application/json" data-wolfviz>{payload}</script>'
                f'<script>{runtime}</script></body></html>')

    def _repr_html_(self):
        # Notebook hosts must permit sandboxed frames and scripts. Never grant same-origin.
        h = self.spec.to_dict()['height'] + 290
        return f'<iframe title="Interactive WolfSymb figure" sandbox="allow-scripts allow-downloads" style="border:0;width:100%;height:{h}px" srcdoc="{html.escape(self.to_html(), quote=True)}"></iframe>'

    def _repr_mimebundle_(self, include=None, exclude=None):
        from .publication import mimebundle
        values=mimebundle(self)
        return {k:v for k,v in values.items() if (include is None or k in include) and (exclude is None or k not in exclude)}

    def mimebundle(self, *, static=False):
        from .publication import mimebundle
        return mimebundle(self, static=static)

    def publish(self, directory, **options):
        from .publication import publish
        return publish(self, directory, **options)

    def publication_svg(self, *, width_mm=None):
        from .publication import publication_svg
        return publication_svg(self, width_mm=width_mm)

    def _render(self, diagnostics=False):
        node = shutil.which('node')
        if node is None:
            raise RuntimeError('SVG export/diagnostics need Node.js. HTML interaction and browser SVG/PNG export need no Node.js or kernel.')
        cmd = [node, str(_ASSETS/'export.cjs')]
        if diagnostics:
            cmd.append('--diagnostics')
        result = subprocess.run(cmd, input=self.to_json(), text=True, capture_output=True, timeout=30)
        if result.returncode:
            raise ValueError('figure rendering failed: '+result.stderr[:1000])
        return json.loads(result.stdout)

    def to_svg(self):
        """Deterministic vector SVG with embedded MathJax glyph paths (Node required)."""
        return self._render()

    def diagnostics(self):
        return self._render(diagnostics=True)

    def save(self, path):
        """Save .html, .json, .svg, or optional CairoSVG .pdf/.png."""
        path = Path(path)
        suffix = path.suffix.lower()
        if suffix in ('.html', '.json', '.svg'):
            content = {'.html': self.to_html, '.json': self.to_json, '.svg': self.to_svg}[suffix]()
            path.write_text(content, encoding='utf-8')
        elif suffix in ('.pdf', '.png'):
            try:
                import cairosvg
            except (ImportError, OSError) as exc:
                raise RuntimeError('Install wolfsymb[viz-export] and native Cairo for PDF/PNG export, or use browser SVG/PNG export.') from exc
            svg = self.to_svg().encode()
            fn = cairosvg.svg2pdf if suffix == '.pdf' else cairosvg.svg2png
            fn(bytestring=svg, write_to=str(path))
            # CairoSVG does not carry SVG metadata into PDF/PNG. Preserve it beside
            # the result so source and numerical limitations remain recoverable.
            metadata = ET.fromstring(svg).find('{http://www.w3.org/2000/svg}metadata')
            manifest = json.loads(metadata.text)
            manifest.update(spec_digest=self.spec.digest, format=suffix[1:],
                            rasterized_layers=['figure'] if suffix == '.png' else manifest['rasterized_layers'])
            path.with_suffix(suffix+'.manifest.json').write_text(
                json.dumps(manifest, indent=2), encoding='utf-8')
        else:
            raise ValueError('supported formats: .html, .json, .svg, .pdf, .png')
        return path

    def show(self):
        """Open a temporary offline HTML figure in the default browser."""
        with tempfile.NamedTemporaryFile(suffix='.html', prefix='wolfviz-', delete=False) as f:
            f.write(self.to_html().encode())
            path = Path(f.name)
        webbrowser.open(path.as_uri())
        return path


from .scene import (Primitive, Style, Transform, style, translate, rotate, scale,
                    point, line, arrow, polygon, rectangle, circle, ellipse, disk,
                    path, bezier, text, annotation, image, group)
__all__ += ['Primitive', 'Style', 'Transform', 'style', 'translate', 'rotate', 'scale',
            'point', 'line', 'arrow', 'polygon', 'rectangle', 'circle', 'ellipse',
            'disk', 'path', 'bezier', 'text', 'annotation', 'image', 'group']

from .composition import overlay, grid, inset, colorbar, ColorBar
__all__ += ['overlay', 'grid', 'inset', 'colorbar', 'ColorBar']

from .scientific import (parametric,polar,list_plot,list_line,step,stem,area,bubble,band,errorbar,list_polar,
                        complex_list,complex_parametric,re_im,abs_arg,Condition,lt,le,gt,ge,eq,
                        density,contour,contourf,implicit,region,vector,stream,stream_density,lic,phase_portrait,
                        complex_plot,complex_density,complex_contour,complex_grid,heatmap,matrix_plot,sparsity,
                        list_contour,list_contourf,triangulation,tripcolor,tricontour,tricontourf)
__all__ += ['parametric','polar','list_plot','list_line','step','stem','area','bubble','band','errorbar','list_polar',
            'complex_list','complex_parametric','re_im','abs_arg','Condition','lt','le','gt','ge','eq',
            'density','contour','contourf','implicit','region','vector','stream','stream_density','lic','phase_portrait',
            'complex_plot','complex_density','complex_contour','complex_grid','heatmap','matrix_plot','sparsity',
            'list_contour','list_contourf','triangulation','tripcolor','tricontour','tricontourf']


def graphics(primitives, *, x=(-1,1), y=(-1,1), title='', xlabel='x', ylabel='y',
             width=840, height=500, theme='paper', axes=True, aspect='equal', clip_to_view=True):
    """Build a standalone 2D scene. Frames: data, normalized panel, viewport pixels.

    Children inherit a group's frame. Matrix A @ B applies B first. Text offsets,
    stroke widths, point/arrow sizes and font sizes are in screen pixels.
    """
    from .scene import materialize
    if isinstance(primitives, Primitive):
        primitives = [primitives]
    return Figure(VisualSpec.from_dict({
        'schema':'wolfsymb.visual/2', 'title':title, 'xlabel':xlabel, 'ylabel':ylabel,
        'width':width, 'height':height, 'domain':[_coordinate(v) for v in x],
        'yrange':[_coordinate(v) for v in y], 'theme':theme, 'quality':'adaptive',
        'inputs':[], 'layers':[], 'scene':materialize([p.to_dict() for p in primitives]),
        'axes':axes, 'aspect':aspect, 'clip_to_view':clip_to_view,
        'provenance':{'compiler':'wolfsymb-scene/0.2','trust':'user_geometry',
                      'coordinate_precision_bits':53},
    }))

from .statistics import (histogram,ecdf,survival,kde,rug,box,violin,quantile,qq,pp,residual,covariance_ellipse,histogram2d,density_histogram,hexbin,kde2d,joint_plot,correlation,bar,pie,mosaic)
__all__ += ['histogram', 'ecdf', 'survival', 'kde', 'rug', 'box', 'violin', 'quantile', 'qq', 'pp', 'residual', 'covariance_ellipse', 'histogram2d', 'density_histogram', 'hexbin', 'kde2d', 'joint_plot', 'correlation', 'bar', 'pie', 'mosaic']

from .views import (time_series,timeline,ohlc,calendar_heatmap,ternary,radar,parallel,smith,graph,tree,dendrogram,sankey,chord,project,spatial,choropleth)
__all__ += ['time_series', 'timeline', 'ohlc', 'calendar_heatmap', 'ternary', 'radar', 'parallel', 'smith', 'graph', 'tree', 'dendrogram', 'sankey', 'chord', 'project', 'spatial', 'choropleth']

from .scientific import fill_between,stacked_area,vector_data,complex_heatmap
__all__ += ['fill_between', 'stacked_area', 'vector_data', 'complex_heatmap']

from .scientific import categorical_heatmap
__all__ += ["categorical_heatmap"]

from .scientific import stacked_curves
__all__ += ["stacked_curves"]

from .program import function_support
__all__ += ["function_support"]

from .interaction import selector, Selector, locator, probe, animate
__all__ += ['selector', 'Selector', 'locator', 'probe', 'animate']

from .three import (light3d,Transform3D,translate3d,rotate3d,scale3d,Primitive3D,camera3d,graphics3d,surface,parametric_surface,parametric3d,mesh,list_plot3d,point3d,line3d,arrow3d,sphere,cuboid,cylinder,cone,polygon3d,text3d,group3d)
__all__ += ['light3d','Transform3D','translate3d','rotate3d','scale3d','Primitive3D','camera3d','graphics3d','surface','parametric_surface','parametric3d','mesh','list_plot3d','point3d','line3d','arrow3d','sphere','cuboid','cylinder','cone','polygon3d','text3d','group3d']

from .advanced import (clip_plane, implicit_plot3d, slice_plot, vector_plot3d, stream_plot3d, volume_plot, list_volume_plot, list_isosurface, list_slice_plot)
__all__ += ['clip_plane','implicit_plot3d','slice_plot','vector_plot3d','stream_plot3d','volume_plot','list_volume_plot','list_isosurface','list_slice_plot']

from .complex_analysis import complex_lab, gpl_continuation, hpl_continuation, ContinuationAdapter
__all__ += ['complex_lab', 'gpl_continuation', 'hpl_continuation', 'ContinuationAdapter']

from .algebra import expression_graph,tensor_network,rewrite_step,rewrite_diff,proof_history,strategy_trace,diagram_source,recheck_diagram,DiagramStep
__all__ += ["expression_graph","tensor_network","rewrite_step","rewrite_diff","proof_history","strategy_trace","diagram_source","recheck_diagram","DiagramStep"]

from .scale import large_list_plot, large_heatmap, unpack_data
__all__ += ['large_list_plot', 'large_heatmap', 'unpack_data']

from .services import sample_plot, enclosure_plot, recheck_enclosures
__all__ += ['sample_plot', 'enclosure_plot', 'recheck_enclosures']

from .publication import verify_publication
__all__ += ["verify_publication"]

from .scale import with_numeric_backend
__all__ += ['with_numeric_backend']

from .publication import wolfbook_adapter
__all__ += ['wolfbook_adapter']

# HG6: visual analysis of hypergeometric germs (fast-path sampling, cuts, paths, sheets, monodromy).
from .hypergeometric import (hyper_complex_plot, hyper_plot, hyper_path, hyper_plane, hyper_path_values,
                             hyper_certainty, hyper_monodromy_figure, hyper_sheets, hyper_riemann, hyper_explorer,
                             appell_f1_slice)
__all__ += ['hyper_complex_plot', 'hyper_plot', 'hyper_path', 'hyper_plane', 'hyper_path_values',
            'hyper_certainty', 'hyper_monodromy_figure', 'hyper_sheets', 'hyper_riemann', 'hyper_explorer',
            'appell_f1_slice']
